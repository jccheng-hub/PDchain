#!/usr/bin/env bash
pixiroot="$PIXI_PROJECT_ROOT"
pixitoml="$pixiroot/pixi.toml"
pixirun="pixi run -m $pixitoml -e"
[[ -n $pixiroot ]] || {
    echo 'Need $PIXI_PROJECT_ROOT to be defined.' >&2
    exit 1
}

usage () { cat << EOF
Usage: update_contigs --oldcontigs OLDCONTIGS --newcontigs NEWCONTIGS
Update contigs string

Options:
  --oldcontigs [str]        Old contigs string
  --newcontigs [str]        New contigs string
  --help                    Display this help and exit
EOF
}

# >>> Defaults >>> {{{
args=($(echo $0 $@ | sed "s/--.*//"))
opts=($(echo $0 $@ | sed "s/--/\n--/" | sed "1d"))
optchk () { [[ " ${opts[*]} " =~ " $1 " ]] && echo 1 || echo 0 ;}
optarg () {
    sed "s/--/\n--/g" <<< "${opts[*]}" |
    sed -n "1,/^$1 /s/^$1 //p" | sed 's/ \+$//'
}

val_opts=(
    newcontigs          oldcontigs 
)

bool_opts=(
    help
)

newcontigs="REQUIRED"
oldcontigs="REQUIRED"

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
[[ $((${#args[@]}-1)) -lt 0 ]] && help="1"
[[ $help == 1 ]] && { usage ; default_vals ; exit ;}
# <<< Defaults <<< }}}

update_contigs () {
    local oldcontigs="$1" newcontigs="$2"
    local oldtab=$(get_newres $oldcontigs | sed 's/:/ /')
    local newtab=$(get_newres $newcontigs | sed 's/:/ /')
    local fixbbres=$(
        echo $oldcontigs | sed -e 's|/|\n|g' -e 's| |\n|g' | sed -n '/^[A-Z]/p' | paste -sd ' '
    )

    # Count total number of residues in newcontigs
    local num=$(sed 's|/| |g' <<< "$newcontigs" | awk '{
        for (i=1; i<=NF; i++) {
            if ($i ~ /^[A-Z]/) {
                ori=$i; sub(/-.*$/,"",ori); sub(/^[A-Z]/,"",ori)
                fin=$i; sub(/^.*-/,"",fin)
                num += fin - ori + 1
            } else {
                ori=$i; sub(/-.*$/,"",ori)
                num += ori
            }
        }
    } END { print num }')

    awk -v fix="$fixbbres" -v num="$num" '
        # Map old left to old right a[old_left] = old_right
        NR == FNR { a[$1]=$2; next }

        # Map old left to new right b[old_left] = new_right
        NR > FNR { for (i in a) if (a[i]==$1) b[i]=$2 }

        END {
            n = split(fix, afix)  # afix[i] = fixed_range (e.g. A7-10)
            idx = 0
            for (i=1; i<=n; i++) {
                ch = substr(afix[i], 1, 1)  # Chain
                pair = afix[i]              # Range (e.g. A7-10)
                sub(/-/, " " ch, pair)      # Remove hyphen (e.g. A7 A10)
                split(pair, apair)          # E.g. apair[1] = A7 ; apair[2] = A10

                ori = substr(b[apair[1]], 2)  # E.g. ori = 7
                fin = substr(b[apair[2]], 2)  # E.g. fin = 10

                ch2_i = ch2_f                      # Previous chain
                ch2_f = substr(b[apair[1]], 1, 1)  # Current chain

                ctg[++c] = sprintf("/%s-%s", ori-idx-1, ori-idx-1)  # Store previous gap

                # Store chain break
                if ( (ch2_i && ch2_i != ch2_f) || (!ch2_i && substr(b[apair[1]], 1, 1) == "B") ) {
                    ctg[++c] = "/0 "
                }

                ctg[++c] = sprintf("/%s", afix[i])  # Store block

                idx = fin
            }
            ctg[++c] = sprintf("/%s-%s\n", num-idx, num-idx)  # Store end gap

            # Print contigs
            for (i=1; i<=c; i++) printf ctg[i]
        }
    ' <(echo "$oldtab") <(echo "$newtab") |
    sed -E -e 's:(^/|^0-0|/0-0$)::g' -e 's: /: :g'
}

if [[ $newcontigs == SKIP ]] ; then
    echo $oldcontigs
elif [[ "$oldcontigs" == "$newcontigs" ]] ; then
    echo $oldcontigs
else
    update_contigs "$oldcontigs" "$newcontigs"
fi
