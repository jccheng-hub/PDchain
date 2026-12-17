#!/usr/bin/env bash
pixiroot="$PIXI_PROJECT_ROOT"
pixitoml="$pixiroot/pixi.toml"
pixirun="pixi run -m $pixitoml -e"
[[ -n $pixiroot ]] || {
    echo 'Need $PIXI_PROJECT_ROOT to be defined.' >&2
    exit 1
}

usage () { cat << EOF
Usage: gen_contigs [RES...]
Generate specific contigs for RFdiffusion

E.g. gen_contigs A3-3 A7-10 A72-72
...could result in the following contigs
23-23/A3-3/11-11/A7-10/39-39/A72-72/57-57

Parameters:
    RES                     Residues to keep in chain+resi format
                            E.g. A9-9
                            E.g. A5-10

Options for default usage:
  --tot_range [str]         Range for total number of residues
                            E.g. --tot_range 180-220
  --gap_range [str]         Range for number of residues per gap
                            E.g. --gap_range 20-100
                            Will be automatically determined from --tot_range if
                            not specified.
  --random_order            Randomize the input RES order

Options for ss usage:
  --ss_to_contigs           Uses input pdb's secondary structure to construct
                            contigs. Secondary structure is determined using
                            the DISICL algorithm (bb dihedral-only approach).
                            Residues on secondary structures are preserved in
                            addition to the RES strings provided.
  --inpdb [str]             Input pdb for determining contigs
  --ss_trim [int]           If using ss_to_contigs, then trims secondary
                            structures based on their sequence distance to
                            loops. Helices are trimmed twice as much.
                            E.g. --ss_trim 1 with an ss string of LLEEEELL
                            allows the two E adjacent L to be rediffused. This
                            effectively treats the ss string as LLLEELLL. If
                            --ss_trim 2 was used instead, then the ss string is
                            effectively LLLLLLLL. If the ss_string was LLHHHHLL
                            with --ss_trim 1, the ss_string will be treated as
                            LLLLLLLL because helices get trimmed twice as much.
                            Can specify with range (e.g. --ss_term 2-4)
  --nterm_trim [int]        Trim specified number of residues from N terminus.
                            Can specify with range (e.g. --nterm_trim 2-4)
  --cterm_trim [int]        Trim specified number of residues from C terminus.
                            Can specify with range (e.g. --cterm_trim 2-4)
  --helix_cap [int]         If a helix stretch surpasses this length, then trim
                            the helix from both ends until it meets this cutoff.
  --sheet_cap [int]         If a beta strand surpasses this length, then trim
                            the strand from both ends until it meets this
                            cutoff.
  --regap                   Redetermine gaps based on default usage.
                            Preserves all fixed backbones after --ss_trim [int]

General options:
  --vary_linkers [int]      Allow linkers to vary by specified INT
  --vary_chance [float]     Percent chance of varying linker lengths
                            Range: 0-100
  --seg_rmv_chance [float]  Percent chance of removing each fixed segmement,
                            making that segment diffusable
                            Will not remove segment if it contains input
                            residues
                            Useful with --ss_to_contigs to remove stretches of
                            secondary structure randomly for diversification
  --nterm_add [int]         Number of residues to add to N-terminus
                            Can specify with range (e.g. --nterm_add 4-8)
  --cterm_add [int]         Number of residues to add to C-terminus
                            Can specify with range (e.g. --cterm_add 4-8)
  --inc_only                When used with --vary_linkers, only allow the linker
                            length to increase
  --dec_only                When used with --vary_linkers, only allow the linker
                            length to decrease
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
    cterm_add           cterm_trim          gap_range           helix_cap           
    inpdb               nterm_add           nterm_trim          seg_rmv_chance      
    sheet_cap           ss_trim             tot_range           vary_chance
    vary_linkers        
)

bool_opts=(
    dec_only            help                inc_only            random_order        
    regap               ss_to_contigs                                               
)

cterm_add="0"
cterm_trim="1"
nterm_add="0"
nterm_trim="1"
seg_rmv_chance="0"
ss_trim="2"
tot_range="180-220"
vary_chance="50"
vary_linkers="0"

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

# Collapse inputs with ranges
collapse_range () {
    awk -v range="$1" 'BEGIN {
        n = split(range, a, "-")
        a[2] = a[2] ? a[2] : a[1]
        for (i=a[1]+0 ; i<=a[2]+0; i++) print i
    }' | shuf -n1
}

ss_trim=$(collapse_range $ss_trim)
nterm_add=$(collapse_range $nterm_add)
cterm_add=$(collapse_range $cterm_add)
nterm_trim=$(collapse_range $nterm_trim)
cterm_trim=$(collapse_range $cterm_trim)

# Extract mintot and addtot
mintot=($(sed 's/-/ /' <<< $tot_range))
addtot=$(echo "${mintot[1]}-$mintot" | bc)

# Default gap_range if not specified
if [[ -z $gap_range ]] ; then
    num_gaps="${#args[@]}"
    mingap="20"
    addgap=$(echo "${mintot[1]} / $num_gaps" | bc)
else
    mingap=($(sed 's/-/ /' <<< $gap_range))
    addgap=$(echo "${mingap[1]}-$mingap" | bc)
fi

# >>> dss_disicl_tab () >>> {{{
dss_disicl_tab () {
    gawk -f - << 'EOF' $@
    BEGIN {
        # DISICL was made by Nagy and Oostenbrink, J. Chem. Inf. Model. 2013
        # This is my attempt to implement an GNU awk version of DISICL
    
        # Define min and max angles for phi and psi
        minphi["a1"][1] = -95    ; minphi["a2"][1] = -107   ; minphi["b1"][1] = -135 
        maxphi["a1"][1] = -40    ; maxphi["a2"][1] = -40    ; maxphi["b1"][1] = -87  
        minpsi["a1"][1] = -70    ; minpsi["a2"][1] = -32    ; minpsi["b1"][1] = 95   
        maxpsi["a1"][1] = -32    ; maxpsi["a2"][1] = -12    ; maxpsi["b1"][1] = 150  
                                         
        minphi["b2"][1] = -175   ; minphi["b2"][2] = -180   ; minphi["b2"][3] = -135
        maxphi["b2"][1] = -135   ; maxphi["b2"][2] = -135   ; maxphi["b2"][3] = -105
        minpsi["b2"][1] = 95     ; minpsi["b2"][2] = 136    ; minpsi["b2"][3] = 150 
        maxpsi["b2"][1] = 136    ; maxpsi["b2"][2] = 180    ; maxpsi["b2"][3] = 180 
    
        minphi["b2"][4] = -180   ; minphi["d"][1] = -150    ; minphi["d"][2]  = -150
        maxphi["b2"][4] = -135   ; maxphi["d"][1] = -67     ; maxphi["d"][2]  = -107
        minpsi["b2"][4] = -180.1 ; minpsi["d"][1] = 8       ; minpsi["d"][2]  = -32 
        maxpsi["b2"][4] = -160   ; maxpsi["d"][1] = 40      ; maxpsi["d"][2]  = 8   
                                         
        minphi["d2"][1] = -165   ; minphi["d1"][1] = -107   ; minphi["dx"][1] = 38 
        maxphi["d2"][1] = -95    ; maxphi["d1"][1] = -40    ; maxphi["dx"][1] = 140
        minpsi["d2"][1] = -70    ; minpsi["d1"][1] = -12    ; minpsi["dx"][1] = -25
        maxpsi["d2"][1] = -32    ; maxpsi["d1"][1] = 8      ; maxpsi["dx"][1] = 75 
                                         
        minphi["g"][1]  = 55     ; minphi["gx"][1] = -113   ; minphi["p"][1]  = -87
        maxphi["g"][1]  = 95     ; maxphi["gx"][1] = -60    ; maxphi["p"][1]  = -30
        minpsi["g"][1]  = -100   ; minpsi["gx"][1] = 50     ; minpsi["p"][1]  = 95 
        maxpsi["g"][1]  = -40    ; maxpsi["gx"][1] = 95     ; maxpsi["p"][1]  = 180
                                         
        minphi["p"][2] = -100    ; minphi["px"][1] = 35     ; minphi["px"][2] = 60  
        maxphi["p"][2] = -60     ; maxphi["px"][1] = 100    ; maxphi["px"][2] = 120 
        minpsi["p"][2] = -180.1  ; minpsi["px"][1] = -180.1 ; minpsi["px"][2] = 150 
        maxpsi["p"][2] = -150    ; maxpsi["px"][1] = -110   ; maxpsi["px"][2] = 180 
                                         
        minphi["z"][1]  = -170
        maxphi["z"][1]  = -113
        minpsi["z"][1]  = 50
        maxpsi["z"][1]  = 95
    
        # Define secondary structure classification
        ssc["H"]["a1-a1"] = "alpha-helix"
        ssc["H"]["a1-a2"] = "alpha-helix"
        ssc["H"]["a2-a1"] = "alpha-helix"
        ssc["H"]["a1-d2"] = "pi-helix"
        ssc["H"]["d2-d2"] = "pi-helix"
        ssc["H"]["d2-a1"] = "pi-helix"
        ssc["H"]["a2-d2"] = "pi-helix"
        ssc["H"]["a2-d2"] = "helix-cap"
        ssc["H"]["d-d2"]  = "helix-cap"
        ssc["H"]["d1-d2"] = "helix-cap"
        ssc["H"]["d2-d"]  = "helix-cap"
        ssc["H"]["b1-a1"] = "helix-cap"
        ssc["H"]["b2-a1"] = "helix-cap"
        ssc["H"]["b2-a2"] = "helix-cap"
        ssc["H"]["p-a1"]  = "helix-cap"
        ssc["H"]["p-a2"]  = "helix-cap"
        ssc["E"]["b2-b2"] = "extended-beta-strand"
        ssc["E"]["b1-b1"] = "normal-beta-strand"
        ssc["E"]["b1-b2"] = "normal-beta-strand"
        ssc["E"]["b2-b1"] = "normal-beta-strand"
        ssc["E"]["b1-p"]  = "beta-cap"
        ssc["E"]["b2-p"]  = "beta-cap"
        ssc["E"]["p-b1"]  = "beta-cap"
        ssc["E"]["p-b2"]  = "beta-cap"
    
        # Iterate through arrays in ascending numerical order
        PROCINFO["sorted_in"] = "@ind_num_asc"
    
        # Define SS priority
        ssp["H"] = 3 ; ssp["E"] = 2 ; ssp["L"] = 1
    
        # Define pi
        PI = atan2(0, -1)
    }
    
    $1 ~ /^(ATOM|HETATM)$/ {
        tlc[$5][$6] = $4                     # residue name (three-letter code)
        elm[$5][$6][$3] = substr($0, 78, 1)  # element
        bfa[$5][$6][$3] = $11                # b-factor / pLDDT
        crd[$5][$6][$3][1] = $7              # x coordinate
        crd[$5][$6][$3][2] = $8              # y coordinate
        crd[$5][$6][$3][3] = $9              # z coordinate
    }
    
    ENDFILE {
        # Get phi and psi angles, then identify DISCL region
        for (chain in crd) for (resi in crd[chain]) {
    
            # Cannot be N or C terminal residues
            if (!(resi-1 in crd[chain] && resi+1 in crd[chain])) continue
    
            # Must have C at N terminus and N at C terminus
            if (!("N"  in crd[chain][resi] &&
                  "CA" in crd[chain][resi] &&
                  "C"  in crd[chain][resi] &&
                  "C"  in crd[chain][resi-1] &&
                  "N"  in crd[chain][resi+1] )) { continue }
    
            # Calculate phi and psi
            phi = calc_dihedral(crd[chain][resi-1]["C"], crd[chain][resi]["N"], crd[chain][resi]["CA"], crd[chain][resi]["C"])
            psi = calc_dihedral(crd[chain][resi]["N"], crd[chain][resi]["CA"], crd[chain][resi]["C"], crd[chain][resi+1]["N"])
    
            # Identify region using phi and psi
            breaksig = 0
            for (reg_i in minphi) {
                for (i in minphi[reg_i]) {
                    if ( phi >= minphi[reg_i][i] &&
                         phi <= maxphi[reg_i][i] &&
                         psi >= minpsi[reg_i][i] &&
                         psi <= maxpsi[reg_i][i] )
                    {
                        reg[chain][resi] = reg_i ; breaksig = 1 ; break
                    }
                }
                if (breaksig) break
            }
        }
    
        # Assign secondary structure
        for (chain in crd) for (resi in crd[chain]) {
    
            # Assign first and last residue of each chain as loops
            if (!(resi-1 in crd[chain] && resi+1 in crd[chain])) {
                if (ss[chain][resi] == "") ss[chain][resi] = "L"
                continue
            }
    
            # Skip assignment of resi + 2 doesn't exist (should already be assigned)
            if (!(resi+2 in crd[chain])) continue
    
            # Get segment type
            reg_i = reg[chain][resi]
            reg_j = reg[chain][resi+1]
            seg_type = "L"
            for (N in ssc) {
                if (reg_i "-" reg_j in ssc[N]) {
                    seg_type = N ; break
                }
            }
    
            # Apply seg_type based on priority
            for (i=0; i<=1; i++) {
                if (ssp[seg_type] > ssp[ss[chain][resi+i]]) {
                    ss[chain][resi+i] = seg_type
                }
            }
        }
    
        for (chain in crd) for (resi in crd[chain]) {
            if ( !("CA" in crd[chain][resi] && "C" in elm[chain][resi]) ) continue
            printf "%s %s %s\n", chain, resi, ss[chain][resi]
        }
    
        delete tlc ; delete bfa ; delete crd ; delete reg ; delete ss
    }
    
    function check_coordinates(crd,    ch, ri, at, x, y, z) {
        # Print out contents of coordinates multi-dimensional array
        # crd: coordinates array | crd[chain][resi][atom][1/2/3] = x/y/z
        for (ch in crd) for (ri in crd[ch]) for (at in crd[ch][ri]) {
            x = crd[ch][ri][at][1]
            y = crd[ch][ri][at][2]
            z = crd[ch][ri][at][3]
            printf "%-8s%-4s%-16s%-16s%-16s\n", ch ri, at, x, y, z
        }
    }
    
    function calc_dist(v1, v2,    dx, dy, dz) {
        # v1: input array 1 | v1[1/2/3] = x/y/z
        # v2: input array 2 | v2[1/2/3] = x/y/z
        dx = v1[1]-v2[1] ; dy = v1[2]-v2[2] ; dz = v1[3]-v2[3]
        return sqrt( dx*dx + dy*dy + dz*dz )
    }
    
    function calc_dist_sq(v1, v2,    dx, dy, dz) {
        # v1: input array 1 | v1[1/2/3] = x/y/z
        # v2: input array 2 | v2[1/2/3] = x/y/z
        dx = v1[1]-v2[1] ; dy = v1[2]-v2[2] ; dz = v1[3]-v2[3]
        return dx*dx + dy*dy + dz*dz
    }
    
    function calc_dihedral(v1, v2, v3, v4,    b1, b2, b3, n1, n2, b2n, m, x, y, rad) {
        # Calculate dihedral angle of v1-v2-v3-v4
        # v1/v2/v3/v4: input array | v[1/2/3] = x/y/z
        vec_sub(v2, v1, b1)
        vec_sub(v3, v2, b2)
        vec_sub(v4, v3, b3) 
        vec_cross(b1, b2, n1)
        vec_cross(b2, b3, n2)
        vec_scale(b2, 1 / vec_mag(b2), b2n)
        vec_cross(b2n, n1, m)
        x = vec_dot(n1, n2)
        y = vec_dot(m, n2)
        rad = atan2(y, x)
        return rad * 180 / PI
    }
    
    function vec_add(v1, v2, vf) {
        # Add two 3D vectors
        # v1: input array 1        | v1[1/2/3] = x/y/z
        # v2: input array 2        | v2[1/2/3] = x/y/z
        # vf: name of output array | vf[1/2/3] = x/y/z
        delete vf ; vf[1] = v1[1]+v2[1] ; vf[2] = v1[2]+v2[2] ; vf[3] = v1[3]+v2[3]
    }
    
    function vec_sub(v1, v2, vf) {
        # Subtract 3D vectors
        # v1: input array 1 | v1[1/2/3] = x/y/z
        # v2: input array 2 | v2[1/2/3] = x/y/z
        # vf: output array  | vf[1/2/3] = x/y/z
        delete vf ; vf[1] = v1[1]-v2[1] ; vf[2] = v1[2]-v2[2] ; vf[3] = v1[3]-v2[3]
    }
    
    function vec_cross(v1, v2, vf) {
        # Cross product of two 3D vectors
        # v1: input array 1 | v1[1/2/3] = x/y/z
        # v2: input array 2 | v2[1/2/3] = x/y/z
        # vf: output array  | vf[1/2/3] = x/y/z
        delete vf
        vf[1] = v1[2]*v2[3] - v1[3]*v2[2] 
        vf[2] = v1[3]*v2[1] - v1[1]*v2[3]
        vf[3] = v1[1]*v2[2] - v1[2]*v2[1]
    }
    
    function vec_dot(v1, v2) {
        # Dot product of two 3D vectors
        # v1: input array 1 | v1[1/2/3] = x/y/z
        # v2: input array 2 | v2[1/2/3] = x/y/z
        return v1[1]*v2[1] + v1[2]*v2[2] + v1[3]*v2[3]
    }
    
    function vec_scale(v, scalar, vf) {
        # Scale a 3D vector
        # v: input array       | v[1/2/3] = x/y/z
        # scalar: scalar value | int
        # vf: output array     | vf[1/2/3] = x/y/z
        delete vf
        vf[1] = scalar * v[1]
        vf[2] = scalar * v[2]
        vf[3] = scalar * v[3]
    }
    
    function vec_mag(v,    a_sq, b_sq, c_sq) {
        # Get magnitude of 3D vector
        # v: input array | v[1/2/3] = x/y/z
        a_sq = v[1] * v[1]
        b_sq = v[2] * v[2]
        c_sq = v[3] * v[3]
        return sqrt( a_sq + b_sq + c_sq )
    }
    
    function vec_norm(v, vf,    mag) {
        # Normalize vector
        # v: input array   | v[1/2/3] = x/y/z
        # vf: output array | vf[1/2/3] = x/y/z
        delete vf ; mag = vec_mag(v) ; vec_scale(v, 1/mag, vf)
    }
EOF
}
# <<< dss_disicl_tab () <<< }}}

gen_contigs_unconditional () {
    local num=$(seq $mintot $((mintot + addtot)) | shuf -n1)
    echo $num-$num
}

# >>> gen_contigs_from_reslist () >>> {{{
gen_contigs_from_reslist () {
    local reslist=($@)
    local numfixed=$(sed 's/ /\n/g' <<< "${reslist[@]}" | awk '
        {
            split($0, a, "-") ; sub(/^[A-Z]/, "", a[1])
            if ( a[2] == "" ) a[2] = a[1]
            for (i=int(a[1]) ; i<=int(a[2]) ; i++) j++
        }

        END { print j }
    ')
    [[ $random_order == 1 ]] && reslist=($(shuf -e ${reslist[@]}))
    [[ $numfixed -gt $mintot ]] && mintot=$numfixed
    mintot=$((mintot - numfixed))
    sed 's/ /\n/g' <<< "${reslist[@]}" |
    awk -v mingap="$mingap" -v addgap="$addgap" \
        -v mintot="$mintot" -v addtot="$addtot" -v n_reslist="${#reslist[@]}" '
    BEGIN {
        srand()

        # Generate initial list of gaps
        n_gaps = n_reslist + 1
        for (i=1 ; i <= n_gaps ; i++) {
            g[i] = int(mingap + rand() * (addgap + 1))
        }

        # Adjust each val in gap so that it fulfills criteria
        gsum = sum_arr(g)
        if ( gsum < mintot ) {
            diff = mintot - gsum
            for (i=1; i<=diff; i++) {
                j = (i - 1) % n_gaps + 1

                if (g[j] >= mingap + addgap) {
                    diff++
                } else {
                    g[j]++
                }
            }
        } else if (gsum > mintot + addtot) {
            diff = gsum - (mintot + addtot)
            for (i=1; i<=diff; i++) {
                j = (i - 1) % n_gaps + 1

                if (g[j] <= mingap) {
                    diff++
                } else {
                    g[j]--
                }
            }
        }

        # Shuffle gap order
        PROCINFO["sorted_in"] = "@ind_num_asc"
        for (i in g) r[rand()] = g[i]
        for (k in r) g[++n] = r[k]

        i = 0
    }

    {
        split($0, a, "-"); ch = substr(a[1], 1, 1); sub(/^[A-Z]/, "",a[1])
        if (a[2] == "") a[2]=a[1]
        printf g[++i] "-" g[i] "/" ch a[1] "-" a[2] "/"
    }

    END {
        if (tries > 10000) exit
        print g[++i]"-"g[i]
    }

    function sum_arr(a,    i, sum) {
        for (i in a) sum += a[i]
        return sum
    }
    '
}
# <<< gen_contigs_from_reslist () <<< }}}

# >>> gen_contigs_from_disicl () >>> {{{
gen_contigs_from_disicl () {
    local inpdb=$1
    local reslist=${@:2}
    local restab=$(dss_disicl_tab $inpdb)
    echo "$restab" |
    gawk -v reslist="$reslist" -v ss_trim="$ss_trim" \
         -v nterm_trim="$nterm_trim" -v cterm_trim="$cterm_trim" \
         -v helix_cap="$helix_cap" -v sheet_cap="$sheet_cap" '
    BEGIN {
        n = split(reslist, a, " ")
        for (i=1; i<=n; i++) {
            ch_i = substr(a[i], 1, 1) ; sub(/^[A-Z]/, "", a[i])
            split(a[i], b, "-") ; if (!b[2]) b[2] = b[1]
            for (j=b[1]; j<=b[2]; j++) reskey[ch_i j] = 1
        }
    }
    ch[NR-1] && $1!=ch[NR-1] { ss_str = ss_str " " }
    { ch[NR]=$1 ; ri[NR]=$2 ; ss[NR]=$3 ; ss_str = ss_str ss[NR] }
    $1 $2 in reskey { key[NR] = 1 }
    END {

        # Make sure ss structures are not adjacent
        gsub(/EH/, "LL", ss_str)
        gsub(/HE/, "LL", ss_str)

        # Cap helix / sheet length
        if (helix_cap || sheet_cap) {
            n = split(ss_str, a, "")
            i=1
            while (i<=n) {

                # Count the number of repeats
                # i is the current index; j is the final index for this repeat
                j = i ; while (a[j] == a[i]) j++ ; rep = j - i
    
                # Check if helix or sheet
                if ( (helix_cap && a[i] == "H" && rep > helix_cap + 0) ||
                     (sheet_cap && a[i] == "E" && rep > sheet_cap + 0) )
                {
                    ss_cap = a[i] == "H" ? helix_cap : sheet_cap
                    cap_trim = int((rep - ss_cap) * 0.5 + 0.5)
                    min_idx = cap_trim
                    max_idx = rep - cap_trim + 1
    
                    insert = ""
                    for (k=1; k<=rep; k++) {
                        if (k <= min_idx || k >= max_idx) {
                            insert = insert "L"
                        } else {
                            insert = insert a[i]
                        }
                    }

                    ss_str = substr(ss_str, 1, i - 1) insert substr(ss_str, j)
                }
    
                i = j  # Skip index to end of current repeat
            }
        }

        # Trim ss_str string
        for (i=1; i<=ss_trim; i++) {
            gsub(/[^L ]L/, "LL", ss_str) ; gsub(/L[^L ]/, "LL", ss_str)
        }

        # Trim ss_str string for helix one more time
        for (i=1; i<=ss_trim; i++) {
            gsub(/HL/, "LL", ss_str) ; gsub(/LH/, "LL", ss_str)
        }

        # Trim N and C termini
        nterm_trim = nterm_trim + 0
        cterm_trim = cterm_trim + 0

        # N-term
        if (nterm_trim > 1) {
            term = "" ; for (i=1; i<=nterm_trim; i++) term = term "L"
            gsub("^.{" nterm_trim "}", term, ss_str)
            gsub(" .{" nterm_trim "}", " " term, ss_str)

        }

        # C-term
        if (cterm_trim > 1) {
            term = "" ; for (i=1; i<=cterm_trim; i++) term = term "L"
            gsub(".{" cterm_trim "}$", term, ss_str)
            gsub(".{" cterm_trim "} ", term " ", ss_str)
        }

        # Slice in key residues
        gsub(" ", "", ss_str)
        gsub(/[^L]/, "X", ss_str)
        for (i=1; i<=NR; i++) {
            if (i in key) {
                ss_str = substr(ss_str, 1, i-1) "X" substr(ss_str, i+1)
            }
        }
        
        # Remake ss array from ss_str
        delete ss ; split(ss_str, ss, "")

        # Make contigs
        c = 1    # index for contigs
        for (i=1; i<=NR; i++) {
            if (ch[i-1] && ch[i-1]!=ch[i]) {
                if (!ctg[c]) { ctg[c] = block }
                ctg[c] = ctg[c] "/0"
                c++
                count = 0
            }
            if (ss[i-1] && ss[i-1]!=ss[i]) { count = 0 } ; count++
            if (ss[i]=="L") {
                block = count "-" count
                if (!ss[i+1] || ss[i+1] != "L" || (ch[i+1] && ch[i+1] != ch[i]) ) {
                    ctg[c] = ctg[c] ? ctg[c] "/" block : block
                }
            } else {
                block = ch[i] (ri[i] - count + 1) "-" ri[i]
                if (!ss[i+1] || ss[i+1] == "L") {
                    ctg[c] = ctg[c] ? ctg[c] "/" block : block
                }
            }
        }
        for (i=1; i<=c; i++) contigs = contigs ? contigs " " ctg[i] : ctg[i]
        print contigs
    }
    '
}
# <<< gen_contigs_from_disicl () <<< }}}

edit_linkers () {
    local contigs="$@"
    echo $contigs | sed 's|/|\n|g' | sed 's/ /\n/g' |
    awk -v dev="$vary_linkers" -v chance="$vary_chance" \
        -v inc="$inc_only" -v dec="$dec_only" '
    BEGIN { srand() ; cutoff = (100 - chance) * 0.01 }
    $0~/[A-Z]/ || $0 == "0" {print $0; next} {
        delete a; split($0, a, "-")
        d = 0 + int(rand()*(dev-0+1)) ; coin = rand()
        if (inc)              { n = a[1] + d }
        else if (dec)         { n = a[1] - d } 
        else if (coin < 0.5)  { n = a[1] + d }
        else if (coin >= 0.5) { n = a[1] - d }
        n = (n > 1) ? n : 1
        if (rand() < cutoff) { print $0 } else { print n"-"n }
    }' | paste -sd '/' | sed 's|/0/|/0 |'
}

reslist=${args[@]:1}

# Generate initial contigs
if [[ $ss_to_contigs == 1 ]] ; then
    [[ -z $inpdb ]] && { echo "Requires --inpdb if invoking --ss_to_contigs"; exit ;}
    contigs=$(gen_contigs_from_disicl $inpdb $reslist)
elif [[ -n $reslist ]] ; then
    contigs=$(gen_contigs_from_reslist $reslist)
else
    contigs=$(gen_contigs_unconditional)
fi

# Vary linkers
contigs=$(edit_linkers $contigs)

# Regap
[[ $ss_to_contigs == 1 && $regap == 1 ]] && {
    ss_reslist=$(echo $contigs | sed 's|/|\n|g' | grep ^[A-Z] | paste -sd ' ')
    contigs=$(gen_contigs_from_reslist $ss_reslist)
}

# Add to N and C terms
[[ $nterm_add -gt 0 || $cterm_add -gt 0 ]] && {
    
    # Check total residue count
    totres=$(sed 's/ /\n/g' <<< "$contigs" | sed 's|/|\n|g' | awk '
        $1 ~ /^[A-Z]/ {
            gsub(/[A-Z]/, "", $0)
            split($0, a, "-")
            a[2] = a[2] ? a[2] : a[1]
            for (i=a[1]+0; i<=a[2]+0; i++) { totres++ }
            next
        }

        $1 !~ /^[A-Z]/ { split($0, a, "-") ; totres += a[1] }

        END { print totres }
    ')

    # Only add residues if the final residue count does not exceed maximum
    [[ $((totres + nterm_add + cterm_add)) -lt $((mintot + addtot)) ]] && {
        contigs=$(
            sed 's/ /\n/g' <<< "$contigs" |
            awk -v nterm_add=$nterm_add -v cterm_add=$cterm_add -v OFS='/' -F '/' '
                $1 !~ /^[A-Z]/ {
                    n = split($1, a, "-")
                    $1 = a[1]+nterm_add "-" a[1]+nterm_add
                }

                $NF !~ /^[A-Z]/ && $NF != 0 {
                    n = split($NF, a, "-")
                    $NF = a[1]+cterm_add "-" a[1]+cterm_add
                }

                $(NF-1) !~ /^[A-Z]/ && $NF == 0 {
                    n = split($(NF-1), a, "-")
                    $(NF-1) = a[1]+cterm_add "-" a[1]+cterm_add
                }

                { print }
            ' | paste -sd ' '
        )
    }
}

# Fixed segments only
[[ $(echo "$seg_rmv_chance > 0" | bc) == 1 ]] && {
    contigs=$(echo $contigs | sed -E 's|[/ ]|\n|g' | sed 's|-| |' |
    awk -v reslist="$reslist" -v seg_rmv_chance="$seg_rmv_chance" '
        BEGIN {
            # Store all fixed residues in res[ch ri]
            n = split(reslist, a, " ")
            for (i=1; i<=n; i++) {
                ch_i = substr(a[i], 1, 1)
                a[i] = substr(a[i], 2)
                split(a[i], b, "-")
                b[2] = b[2] ? b[2] : b[1]
                for (j=b[1]+0; j<=b[2]+0; j++) { res[ch_i j]++ }
            }

            # Calculate chance to keep fixed segment
            chance = (100 - seg_rmv_chance) * 0.01

            srand()      # Initialize seed
            block_i = 1  # Initialize block id
        }

        # --- awk snippet --- # {{{
        $1 ~ /^[1-9]/ {
            block[block_i] += $1 ; next  # Track residue count for linker block
        }

        $1 ~ /^[A-Z]/ {

            # Extract chain and residue index
            ch = substr($1, 1, 1)
            ri1 = substr($1, 2) + 0
            ri2 = $2 ? $2 + 0 : ri1

            # Check if fixedblock has fixed residues
            fixedres_in_block = 0
            for (i=ri1; i<=ri2; i++) {
                if (ch i in res) { fixedres_in_block = 1 ; break }
            }

            # Keep fixedblock with dice roll
            if (rand() < chance) {
                if (block[block_i]!="") block_i++
                block[block_i++] = ch ri1 "-" ri2
            } else if (fixedres_in_block == 1) {

                # Only keep stretch containing fixed residues
                head = tail = 0
                for (i=ri1; i<=ri2; i++) {
                    if (ch i in res) {
                        head = head ? head : i
                        tail = i
                    }
                }

                # Add to masked block, make fixed block, then start the next masked block
                block[block_i] += head - ri1
                if (block[block_i]!="") block_i++
                block[block_i++] = ch head "-" tail
                block[block_i] += ri2 - tail
            } else {
                block[block_i] += ri2 - ri1 + 1
            }

            next
        }

        $1 == "0" {
            if (block[block_i] != "") block_i++
            block[block_i++] = "chainbreak"
        }
        # }}}

        END {
            # Extract contigs
            contigs = ""
            for (i=1; i<=block_i; i++) {
                if (block[i] ~ /^[1-9]/) {
                    contigs = contigs "/" block[i] "-" block[i]
                } else if (block[i] ~ /^[A-Z]/) {
                    contigs = contigs "/" block[i]
                } else if (block[i] == "chainbreak") {
                    contigs = contigs "/0 "
                }
            }
            sub(/^\//, "", contigs)
            gsub(/ \//, " ", contigs)
            print contigs
        }
        '
    )
}

# Output
echo $contigs
