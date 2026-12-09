#!/usr/bin/env bash
pixiroot="$PIXI_PROJECT_ROOT"
pixitoml="$pixiroot/pixi.toml"
pixirun="pixi run -m $pixitoml -e"
[[ -n $pixiroot ]] || {
    echo 'Need $PIXI_PROJECT_ROOT to be defined.' >&2
    exit 1
}

usage () { cat << EOF
Usage: predic_cycpep PDB...
Predict structural ensemble for cyclic peptides.

From Bhardwaj, G., Mulligan, V. K., Bahl, C. D., et al. Nature 2016

Parameters:
    PDB                     Input PDB

Options:
  --chain [str]             Chain of cyclic peptide
  --perc [float]            Top percent of conformer pool to keep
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
    chain           nstruct             outdir              perc
    suffix
)

bool_opts=(
    help
)

chain="A"
nstruct="1000"
outdir="."
perc="100"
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

tmpdir=$(mktemp -d ${TMPDIR%/}/tmp_${USER}_XXXXXX)
trap 'rm -rf $tmpdir' EXIT

mkdir -p $outdir

inpdbs=(${args[@]:1})
for inpdb in ${inpdbs[@]} ; do
    bn=$(basename ${inpdb%.*})
    peppdb="$tmpdir/peptide.pdb"
    seqtxt="$tmpdir/seq.txt"
    tmppool="$tmpdir/pool"
    mkdir -p $tmppool


    echo -n "Predicting the following cyclic peptide: "
    awk -v ch="$chain" '
        $1~/^(ATOM|HETATM)$/ && $3=="CA" && $5==ch {print $4}
    ' $inpdb | paste -sd ' ' | tee $seqtxt
    
    awk -v ch="$chain" '$1~/^(ATOM|HETATM)$/ && $5==ch' $inpdb > $peppdb

    outpdb="$outdir/${bn}_${suffix}.pdb"
    [[ -e $outpdb ]] && {
        echo "$outpdb already exists, skipping..."
        continue
    }

    sed -E 's/^ {4}//' << EOF | pixi run -e pyrosetta python
    import pyrosetta
    from pyrosetta.rosetta.protocols.cyclic_peptide_predict import SimpleCycpepPredictApplication
    
    flags = '''
        -in:file:native $peppdb
        -cyclic_peptide:sequence_file $seqtxt
        -cyclic_peptide:min_genkic_hbonds 0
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

    allpred=$(echo $tmppool/*.pdb)

    sed -E 's/^ {4}//' << EOF | python
    import math
    from pymol import cmd
    
    def calc_pnear(rmsds, reus, lam=1.5, kbt=1.0):
        # rmsds and reus are each lists
        # rmsds[0] should line up with reus[0], etc.
        # lam is the RMSD in Angstroms to be considered native
        # kbt is the thermal energy as 1.0 REU
    
        sum_n = 0.0
        sum_d = 0.0
        for rmsd, reu in zip(rmsds, reus):
            rmsd, reu = float(rmsd), float(reu)
            a = math.exp(-(rmsd * rmsd) / (lam * lam))
            b = math.exp(-(reu) / kbt)
            sum_n += a * b
            sum_d += b
        return sum_n / sum_d
    
    oripdb = '$inpdb'
    allpred = '$allpred'.split()
    
    # Loop through each prediction
    files = []
    rmsds = []
    reus = []
    cmd.load(oripdb, 'oripdb')
    for pep in allpred:
    
        # Align and write RMSD
        cmd.load(pep, 'pep')
        aln = cmd.align('pep and name N+CA+C+O', 'oripdb and chain $chain and name N+CA+C+O', cycles=0)
        with open(pep, 'a') as file:
            file.write(f'rmsd_bb {aln[0]}\n')
    
        # Generate list of RMSDs and REUs
        with open(pep, 'r') as file:
            for line in file:
                fields = line.split()
                if len(fields) >= 2 and fields[0] == "TOTAL_SCORE:":
                    files.append(pep)
                    rmsds.append(float(aln[0]))
                    reus.append(float(fields[1]))
    
        # Save aligned structure
        cmd.save(pep, 'pep')
        cmd.delete('pep')
    
    cmd.delete('oripdb')
    
    # Save the top structures (based on REUs)
    sort_ind = sorted(range(len(reus)), key=reus.__getitem__)
    n = int(len(reus) * $perc * 0.01)
    n = 1 if n == 0 else n
    sum_reu = 0
    sum_rmsd = 0
    cmd.create('multi', 'none')
    for i in range(0, n):
        j = sort_ind[i]
        sum_reu += reus[j]
        sum_rmsd += rmsds[j]
        cmd.load(files[j], 'newobj')
        cmd.create('multi', 'newobj', 0, -1)
        cmd.delete('newobj')
    
    # Output file
    cmd.save('$tmpdir/output.pdb', 'multi', 0)
    lam = 1.5
    pnear = calc_pnear(rmsds, reus, lam=lam)
    avg_reu = sum_reu / n
    avg_rmsd = sum_rmsd / n
    with open('$tmpdir/output.pdb', 'a') as file:
        file.write(f'n_top {n}\n')
        file.write(f'avg_reu {avg_reu}\n')
        file.write(f'avg_rmsd {avg_rmsd}\n')
        file.write(f'pnear {pnear}\n')
EOF

    echo "nstruct $nstruct" >> $tmpdir/output.pdb
    echo seq $(cat $seqtxt) >> $tmpdir/output.pdb
    tail -n6 $tmpdir/output.pdb
    cp $tmpdir/output.pdb $outpdb
    rm -r $tmpdir/* 2>/dev/null
done
