#!/usr/bin/env bash
pixiroot="$PIXI_PROJECT_ROOT"
pixitoml="$pixiroot/pixi.toml"
pixirun="pixi run -m $pixitoml -e"
[[ -n $pixiroot ]] || {
    echo 'Need $PIXI_PROJECT_ROOT to be defined.' >&2
    exit 1
}

usage () { cat << EOF
Usage: get_newres CONTIGS
Generate a map between old residues and new residues using the input contigs.

Parameters:
    CONTIGS                 Input contigs string. If the keyword "SKIP" is used,
                            then the input PDB (--inpdb) is used to infer the
                            contigs string.

Options:
  --inpdb [str]             Input PDB. Needed if using the "SKIP" contigs.
  --oldres [str]            List of old residues to map. If specified, the
                            output map will only have these old residues.
                            E.g. --oldres A9-10 A21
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
    inpdb               oldres
)

bool_opts=(
    help
)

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

contigs="${args[@]:1}"

# If contigs is SKIP, then execute this block
[[ $contigs == "SKIP" ]] && {
    if [[ -n $inpdb ]] ; then
        awk -v oldres="$oldres" '
            BEGIN {
                n = split(oldres, a, " ")
                for (i=1; i<=n; i++) {
                    split(a[i], b, "-")     ; ch_o = substr(b[1], 1, 1)
                    sub(/^[A-Z]/, "", b[1]) ; if (b[2]=="") b[2]=b[1]
                    for (j=b[1]+0; j<=b[2]+0; j++) res_o[ch_o j] = 1
                }
            }

            $1~/^(ATOM|HETATM)$/ && $3=="CA" && $NF!~/CA/ {
                if (oldres!="" && !($5 $6 in res_o)) next
                print $5 $6 ":" $5 $6
            }
        ' $inpdb
    else
        echo "SKIP_REQUIRES_INPDB"
    fi
    exit
}

# Reorganize contigs
contigs=$(
    sed 's|/0 | |' <<< $contigs | sed 's/ /\n/g' |
    sort | awk '$0!~/^[ ]*$/ {a[++n]=$0} END {
        for (i=1; i<n; i++) {
            print a[i]"/0 "
        }
        print a[n]
    }' | paste -sd ' '
)

# Generate map
sed -e 's| \+| |' -e 's|/|\n|g' -e 's/ /\n/g' <<< "$contigs" |
awk -v oldres="$oldres" -F '-' '
    BEGIN {
        n = split(oldres, a, " ")
        for (i=1; i<=n; i++) {
            split(a[i], b, "-")     ; ch_o = substr(b[1], 1, 1)
            sub(/^[A-Z]/, "", b[1]) ; if (b[2]=="") b[2]=b[1]
            for (j=b[1]+0; j<=b[2]+0; j++) res_o[ch_o j] = 1
        }
        s = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
        split(s, ch, "") ; ch_i = 1 ; resi = 1
    }
    $1 == 0 || $1 == "0" { ch_i++ ; next }
    $1 ~ /^[0-9]/ { resi += $1 ; next }
    $1 ~ /^[A-Z]/ {
        ch_o = substr($1, 1, 1)  ;  sub(/^[A-Z]/, "", $1)
        for (i=$1+0; i<=$2+0; i++) {
            if ( oldres && !(ch_o i in res_o) ) { resi++ ; continue }
            print ch_o i ":" ch[ch_i] resi++
        }
    }
'
