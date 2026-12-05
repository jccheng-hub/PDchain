#!/usr/bin/env bash
pixiroot="$PIXI_PROJECT_ROOT"
pixitoml="$pixiroot/pixi.toml"
pixirun="pixi run -m $pixitoml -e"
[[ -n $pixiroot ]] || {
    echo 'Need $PIXI_PROJECT_ROOT to be defined.' >&2
    exit 1
}

usage () { cat << EOF
Usage: simple_cycpep_predict PDB
Predict structural ensemble for cyclic peptide.

From Bhardwaj, G., Mulligan, V. K., Bahl, C. D., et al. Nature 2016

Parameters:
    PDB                     Input PDB

Options:
  --chain [str]             Chain of cyclic peptide
  --perc [float]            Top percent of conformer pool (based on Rosetta) to
                            output and use for backbone RMSD calculation.
  --nstruct [int]           Number of cyclization attempts
  --outdir [str]            Output directory
  --suffix [str]            Output suffix
  --help                    Display this help and exit
EOF
}

# --- Defaults --- # {{{
args=($(echo $0 $@ | sed "s/--.*//"))
opts=($(echo $0 $@ | sed "s/--/\n--/" | sed "1d"))
optchk () {
    [[ " ${opts[*]} " =~ " $1 " ]] && echo 1 || echo 0
}
optarg () {
    sed "s/--/\n--/g" <<< "${opts[*]}" |
    sed -n "1,/^$1 /s/^$1 //p" | sed 's/ \+$//'
}

val_opts=(
    chain               nstruct             outdir              perc
    suffix
)

bool_opts=(
    help
)

chain="A"
nstruct="100"
outdir="."
perc="10"
suffix="genkic"

default_vals () {
    [[ ${#val_opts[@]} -ge 1 ]] && {
        echo -e "\nDefaults:"
        for opt in ${val_opts[@]} ; do
            [[ -n ${!opt} ]] && echo "  --${opt} ${!opt}" || echo "  --${opt} NONE"
        done | sort | xargs printf "  %-19s %-19s %-19s %-s\n"
    }
    [[ ${#bool_opts[@]} -ge 1 ]] && {
        echo -e "\nFlags:"
        sed 's/ /\n/g' <<< "${bool_opts[@]}" |
        sed 's/^/--/g' | xargs printf "  %-39s %-s\n"
    }
}

all_opts=()
for opt in ${bool_opts[@]} ; do
    [[ $(optchk --$opt) == 1 ]] && all_opts+=(--$opt)
    declare "$opt=$(optchk --$opt)"
done
for opt in ${val_opts[@]} ; do
    val=$(optarg --${opt})
    [[ -n $val ]] && declare "$opt=$val"
    [[ ${!opt} == REQUIRED ]] && help="1"
    [[ -n ${!opt} ]] && all_opts+=(--$opt ${!opt})
done
[[ $((${#args[@]}-1)) -lt 1 ]] && help="1"
[[ $help == 1 ]] && { usage ; default_vals ; exit 1 ;}
# }}}

inpdb=${args[1]}
tmpdir=$(mktemp -d ${TMPDIR%/}/tmp_${USER}_XXXXXX)
trap 'rm -rf $tmpdir' EXIT
peppdb="$tmpdir/peptide.pdb"
seqtxt="$tmpdir/seq.txt"
tmppool="$tmpdir/pool"

echo -n "Predicting the following cyclic peptide: "
awk -v ch="$chain" '
    $1~/^(ATOM|HETATM)$/ && $3=="CA" && $5==ch {print $4}
' $inpdb | paste -sd ' ' | tee $seqtxt

awk -v ch="$chain" '$1~/^(ATOM|HETATM)$/ && $5==ch' $inpdb > $peppdb

bn=$(basename ${inpdb%.*})

mkdir -p $outdir $tmppool

pixi run -e pyrosetta python << EOF
import pyrosetta
from pyrosetta.rosetta.protocols.cyclic_peptide_predict import SimpleCycpepPredictApplication

flags = '''
    -in:file:native $peppdb
    -cyclic_peptide:sequence_file $seqtxt
    -cyclic_peptide:min_genkic_hbonds 0
    -cyclic_peptide:genkic_min_solution_count 10
    -out:nstruct $nstruct
    -out:path:all $tmppool
    -out:file:o ${bn}_
    -mute all
    -unmute protocols.cyclic_peptide_predict.SimpleCycpepPredictApplication
'''
rosetta_opts = ' '.join(flags.split())

pyrosetta.init(rosetta_opts)

app = SimpleCycpepPredictApplication()
app.run()
EOF

n_total=$(echo $tmppool/*.pdb | wc -w)
n=$(awk "BEGIN {print int($n_total * $perc * 0.01) }" | sed 's/^0$/1/')
m=$(awk "BEGIN {print $n + 1}")

echo "A total of $n_total structures were generated. Keeping the top $n designs based on Rosetta score."

tormv=($(grep -H "^TOTAL_SCORE: " $tmppool/*.pdb | sort -k2n | tail -n +$m | cut -d: -f1))
[[ ${#tormv[@]} -gt 0 ]] && {
    echo "Removing ${#tormv[@]} predicted structures."
    rm ${tormv[@]}
}

passed=$(echo $tmppool/*.pdb)

python << EOF
from pymol import cmd

oripdb = '$inpdb'
passed = '$passed'.split()

cmd.load(oripdb, 'oripdb')
cmd.create('multi', 'none')
for pep in passed:
    cmd.load(pep, 'pep')
    aln = cmd.align('pep and name N+CA+C+O', 'oripdb and chain $chain and name N+CA+C+O', cycles=0)
    with open(pep, 'a') as file:
        file.write(f'rmsd_bb {aln[0]}\n')
    cmd.create('multi', 'pep', 0, -1)
    cmd.delete('pep')
cmd.save('$tmpdir/output.pdb', 'multi', 0)
EOF

avg_reu=$(grep -H "^TOTAL_SCORE: " $tmppool/*.pdb | awk '{sum+=$2;n++} END {print sum/n}')
avg_rmsd_bb=$(grep -H "^rmsd_bb " $tmppool/*.pdb | awk '{sum+=$2;n++} END {print sum/n}')

cat << EOF | tee -a $tmpdir/output.pdb
avg_fin_reu $avg_reu
avg_rmsd_bb $avg_rmsd_bb
EOF

cp $tmpdir/output.pdb $outdir/${bn}_${suffix}.pdb
