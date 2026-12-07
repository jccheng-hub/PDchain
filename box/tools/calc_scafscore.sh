#!/usr/bin/env bash
pixiroot="$PIXI_PROJECT_ROOT"
pixitoml="$pixiroot/pixi.toml"
pixirun="pixi run -m $pixitoml -e"
[[ -n $pixiroot ]] || {
    echo 'Need $PIXI_PROJECT_ROOT to be defined.' >&2
    exit 1
}

usage () { cat << EOF
Usage: calc_scafscore INPDB... [OPTIONS]
Calculate scaffold-only metrics for input PDBs. The backbone atoms are used to
infer a CB position at each residue, resulting in a poly-ala scaffold. This
poly-ala scaffold is then used for the calculation various metrics meant to
assess the quality of the scaffold in a sequence-agnostic way.

If focus residues are provided (with --chri and/or --resn), then additional
metrics for those residues will also be provided. If designing a ligand binder
or a protein binder, then the focus residues would be the ligand or hotspot
residues, respectively. Additional explanation for the metrics are provided in
the Metrics section.

Parameters:
    INPDB                   Input PDB

Options:
  --chri [str]              Focus residues (e.g. ligands) using chain+resi
                            format.
                            E.g. --chri X1
  --resn [str]              Focus residues using residue name.
                            E.g. --resn IGP
  --nbr_count [float]       Number of residues closest to focus residues to
                            include as a neighbor set. Used for calculating
                            certain metrics involving focus residues.
                            Uses all residues if not specified.
  --help                    Display this help and exit.

Metrics:
    rog_ala                 Unweighted radius of gyration. Treats all poly-Ala
                            heavy atoms as equal mass.
    clash                   Number of atomic clashes between focus atoms and
                            the poly-Ala backbone.
    face_neighbors          Number of neighboring residues facing focus atoms.
                            To be counted as a face neighbor, a residue must:
                            - have its projected CB be within 8 angstroms of
                              any focus atom.
                            - cannot have its projected CB be within 4 angstroms
                              of any focus atom.
                            - have it CA be further away than its projected CB
                              relative to any focus atom.
    foc_rog_ala             Unweighted radius of gyration around focus residues
EOF
}

# >>> Defaults >>> {{{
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
    chri                nbr_count           resn                
)

bool_opts=(
    help                                                        
)

nbr_count="40"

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
[[ $help == 1 ]] && { usage ; default_vals ; exit ;}
# <<< Defaults <<< }}}

# Initialize
inpdbs=(${args[@]:1})
all_mets=(
    rog_ala             clash               face_neighbors      face_foc_ratio
    foc_rog_ala
)
mets="${all_mets[@]}"

gawk_script='
    BEGINFILE {
        if (!chri)    chri = "'"$chri"'"
        if (!resn)    resn = "'"$resn"'"
    
        if (chri == "" && resn == "") {
            skip_extra_metrics = 1
        } else {
            skip_extra_metrics = 0
        }
    
        if (chri != "" || resn != "") {
            chri = expand_range(chri)
            split(chri, a) ; for (i in a) foc_chri[a[i]] = 1
            split(resn, a) ; for (i in a) foc_resn[a[i]] = 1
        }
    
        delete all ; delete foc ; delete nfc
    }
    
    $1~/^('"${mets// /|}"')/ { next } 1
    
    $1!~/^(ATOM|HETATM)$/ || $NF == "H" { next }
    
    {
        all[$5][$6][$3][1] = $7 ; all[$5][$6][$3][2] = $8 ; all[$5][$6][$3][3] = $9
        elem[$5][$6][$3] = $NF
    }
    
    $5 $6 in foc_chri || $4 in foc_resn {
        foc[$5][$6][$3][1] = $7 ; foc[$5][$6][$3][2] = $8 ; foc[$5][$6][$3][3] = $9
        next
    }
    
    {
        nfc[$5][$6][$3][1] = $7 ; nfc[$5][$6][$3][2] = $8 ; nfc[$5][$6][$3][3] = $9
    }
    
    ENDFILE {
        # Make poly alanine scaffold
        extract_atoms(all, all_ala, "N CA C O") ; add_cb(all_ala)
        extract_atoms(nfc, nfc_ala, "N CA C O") ; add_cb(nfc_ala)
    
        rog_ala = calc_arog(all_ala)
        print "rog_ala " rog_ala
    
        # Chain-specific base metrics
        for (ch in all_ala) {
            copy_array(all_ala[ch], all_i[ch])
            rog_ala_i = calc_arog(all_i)
            printf "rog_ala_%s %s\n", ch, rog_ala_i
            delete all_i
        }
        
        # Additional metrics with focus residues
        if (skip_extra_metrics == 0) {
            clash = count_clashes(foc, nfc_ala)
            face_neighbors = count_face_neighbors(foc, nfc_ala)
            foc_rog_ala = calc_focus_arog(foc, nfc_ala)
            n_foc = count_atoms(foc)

            print "clash " clash
            print "face_neighbors " face_neighbors
            print "face_foc_ratio " face_neighbors / n_foc
            print "foc_rog_ala " foc_rog_ala
        }
    
        delete all ; delete all_ala ; delete nfc ; delete nfc_ala ; delete foc
    }
    
    # --- All Awk Functions --- # {{{
    function calc_focus_arog(obj1, obj2,
                             ch1, ri1, at1, ch2, ri2, at2, sum_sqdev, dsq,
                             i, n, a, k)
    {
        # Calculate approximate radius of gyration of obj2 using obj1
        # For every atom in obj1, the closest 20 residues are used for calculating
        # the squared deviation.
    
        # Iterate over every atom in obj1
        PROCINFO["sorted_in"] = "@val_num_asc"
        n = sum_sqdev = 0
        for (ch1 in obj1) for (ri1 in obj1[ch1]) for (at1 in obj1[ch1][ri1]) {
    
            # Calculate squared distances with obj2 atoms
            delete a
            for (ch2 in obj2) for (ri2 in obj2[ch2]) for (at2 in obj2[ch2][ri2]) {
                dsq = calc_dist_sq(obj1[ch1][ri1][at1], obj2[ch2][ri2][at2])
                if (a[ch2 ri2] == "") {
                    a[ch2 ri2] = dsq
                } else {
                    a[ch2 ri2] = a[ch2 ri2] < dsq ? a[ch2 ri2] : dsq
                }
            }
    
            # Get sum of squared deviations for the closest 20 residues
            i = 0
            for (k in a) {
                sum_sqdev += a[k] ; n++
                i++ ; if (i>=20) break
            }
        }
        if (n==0) return 9999
        return sqrt(sum_sqdev / n)
    }
    
    function extract_atoms(obj1, obj2, atom_list,    i, a, atom_key, ch, ri, at) {
        # Create obj2 from obj1 using only the specified atoms from obj1
        # E.g. extract_atom(full_pose, bb_only, "N CA C O")
        # obj1: object 1 | obj[chain][resi][atom][1/2/3] = x/y/z
        # obj2: object 2 | obj[chain][resi][atom][1/2/3] = x/y/z
        # atom_list: space-delimited string of atom names
        delete obj2
        split(atom_list, a, " ") ; for (i in a) { atom_key[a[i]]++ }
        for (ch in obj1) for (ri in obj1[ch]) for (at in obj1[ch][ri]) {
            if (at in atom_key) {
                for (i=1; i<=3; i++) { obj2[ch][ri][at][i] = obj1[ch][ri][at][i] }
            }
        }
    }
    
    function count_face_neighbors(obj1, obj2,
                                  dcut1, dcut2, cln2, face, n_face,
                                  maxnbr, minnbr,
                                  ch1, ri1, at1, ch2, ri2, at2, i, k)
    {
        # Calculates number of obj1 neighbors in obj2 "facing" obj1.
        # For a residue in obj2 to be counted as a face neighbor, it must fulfill
        # the following criteria:
        # - CB must be between 4 angstroms and 8 angstroms away from the closest obj1 atom
        # - CA must be further away from that same obj1 atom than CB
        # obj1: object 1 | obj[chain][resi][atom][1/2/3] = x/y/z
        # obj2: object 2 | obj[chain][resi][atom][1/2/3] = x/y/z
        # Dependencies: extract_atoms(obj1, obj2, atom_list), calc_dist_sq(at1, at2)
        dcut1 = dcut1 ? dcut1 : 4 ; dcut1 = dcut1 * dcut1
        dcut2 = dcut2 ? dcut2 : 8 ; dcut2 = dcut2 * dcut2
    
        extract_atoms(obj2, cln2, "N CA C O CB")
    
        # Find all face neighbors within min and max cutoffs
        for (ch2 in cln2) for (ri2 in cln2[ch2]) {
            for (ch1 in obj1) for (ri1 in obj1[ch1]) for (at1 in obj1[ch1][ri1]) {
                d_sq_ca = calc_dist_sq(obj1[ch1][ri1][at1], cln2[ch2][ri2]["CA"])
                d_sq_cb = calc_dist_sq(obj1[ch1][ri1][at1], cln2[ch2][ri2]["CB"])
    
                if (d_sq_cb <= dcut1) {
                    minnbr[ch2 ri2] = 1
                } else if (d_sq_cb <= dcut2 && d_sq_cb < d_sq_ca) {
                    maxnbr[ch2 ri2] = 1
                }
            }
        }
    
        # Find all face neighbors within max cutoff but not within min cutoff
        for (k in maxnbr) { if (! (k in minnbr) ) face[k] = 1 }
    
        n_face = 0 ; for (k in face) n_face++
        return n_face
    }
    
    function copy_array(orig, copy,    k) {
        delete copy
        for (k in orig) {
            if (typeof(orig[k]) == "array") {
                copy_array(orig[k], copy[k])
            } else {
                copy[k] = orig[k]
            }
        }
    }
    
    function count_clashes(obj1, obj2,
                           cut1_sq, cut2_sq, clashes, d_sq,
                           ch1, ri1, at1, ch2, ri2, at2, i, n, a)
    {
        # Count number of clashes between two objects while accounting for
        # potential h-bonds. Input objects must be mutually exclusive.
        # obj1: object 1 | obj[chain][resi][atom][1/2/3] = x/y/z
        # obj2: object 2 | obj[chain][resi][atom][1/2/3] = x/y/z
        # Dependencies: elem[chain][resi][atom] = element, calc_dist_sq(obj1, obj2)
    
        cut1_sq = 3.4 * 3.4  # non H-bond clash (2 x carbon vdW radius)
        cut2_sq = 2.7 * 2.7  # H-bond clash
    
        clashes = 0
        for (ch1 in obj1) for (ri1 in obj1[ch1]) for (at1 in obj1[ch1][ri1]) {
            for (ch2 in obj2) for (ri2 in obj2[ch2]) for (at2 in obj2[ch2][ri2]) {
                d_sq = calc_dist_sq(obj1[ch1][ri1][at1], obj2[ch2][ri2][at2])
    
                if (elem[ch1][ri1][at1]~/^(N|O)$/ && elem[ch2][ri2][at2]~/^(N|O)$/) {
                    if (d_sq < cut2_sq) clashes++
                } else {
                    if (d_sq < cut1_sq) clashes++
                }
            }
        }
        return clashes
    }
    
    function check_object(obj,    ch, ri, at, x, y, z) {
        # Print out contents of object
        # obj: object | obj[chain][resi][atom][1/2/3] = x/y/z
        for (ch in obj) for (ri in obj[ch]) for (at in obj[ch][ri]) {
            x = obj[ch][ri][at][1]
            y = obj[ch][ri][at][2]
            z = obj[ch][ri][at][3]
            printf "%-2s%-6s%-4s%-16s%-16s%-16s\n", ch, ri, at, x, y, z
        }
    }

    function count_atoms(obj,    ch, ri, at, n) {
        # Count the number of atoms in object
        # obj: object | obj[chain][resi][atom][1/2/3] = x/y/z
        n = 0
        for (ch in obj) for (ri in obj[ch]) for (at in obj[ch][ri]) n++
        return n
    }
    
    function calc_arog(obj,    mp, i, j, d, sum, n) {
        # Calculate approximate ROG: treats all atoms as identical mass
        # obj: object | obj[chain][resi][atom][1/2/3] = x/y/z
        # mp: midpoint | mp[1/2/3] = x/y/z
        if (typeof(mp) != "array") midpoint(obj, mp)
        for (ch in obj) for (ri in obj[ch]) for (at in obj[ch][ri]) {
            d = calc_dist(mp, obj[ch][ri][at]) ; sum+=d*d ; n++
        }
        if (n > 0) { return sqrt(sum / n) } else { return 9999 }
    }
    
    function midpoint(obj, mp,    ch, ri, at, x, y, z, n) {
        # Get midpoint of all atoms in obj
        # obj: object | obj[chain][resi][atom][1/2/3] = x/y/z coord
        # mp: midpoint | mp[1/2/3] = x/y/z
        delete mp
        for (ch in obj) for (ri in obj[ch]) for (at in obj[ch][ri]) {
            x+=obj[ch][ri][at][1] ; y+=obj[ch][ri][at][2] ; z+=obj[ch][ri][at][3] ; n++
        }
        if ( n > 0 ) { mp[1] = x / n ; mp[2] = y / n ; mp[3] = z / n }
    }
    
    function add_cb(obj,    i, ch, ri, v, v1, v2, v3, vec_cb, vf, norm_n, norm_c, norm_k, norm_b) {
        # Adds CB atom to object based on positions of N, CA, and C
        # Will overwrite existing CB atom
        # obj : object | obj[chain][resi][atom][1/2/3] = x/y/z
        for (ch in obj) for (ri in obj[ch]) {
            if ("N" in obj[ch][ri] && "CA" in obj[ch][ri] && "C" in obj[ch][ri]) {
                vec_sub(obj[ch][ri]["N"], obj[ch][ri]["CA"], v) ; vec_norm(v, norm_n)
                vec_sub(obj[ch][ri]["C"], obj[ch][ri]["CA"], v) ; vec_norm(v, norm_c)
                vec_cross(norm_n, norm_c, v)                    ; vec_norm(v, norm_k)
                vec_add(norm_n, norm_c, v)                      ; vec_norm(v, norm_b)
    
                vec_scale(norm_b, -0.57735, v1)
                vec_scale(norm_k,  0.81649, v2)
                vec_add(v1, v2, v3)
                vec_scale(v3, 1.52, vec_cb)
                vec_add(obj[ch][ri]["CA"], vec_cb, vf)
    
                for (i=1; i<=3; i++) { obj[ch][ri]["CB"][i] = vf[i] }
            }
        }
    }
    
    function calc_dist(a, b,    dx, dy, dz) {
        # a: a[1/2/3] = x/y/z
        # b: b[1/2/3] = x/y/z
        dx = a[1]-b[1] ; dy = a[2]-b[2] ; dz = a[3]-b[3]
        return sqrt( dx*dx + dy*dy + dz*dz )
    }
    
    function calc_dist_sq(a, b,    dx, dy, dz) {
        # a: a[1/2/3] = x/y/z
        # b: b[1/2/3] = x/y/z
        dx = a[1]-b[1] ; dy = a[2]-b[2] ; dz = a[3]-b[3]
        return dx*dx + dy*dy + dz*dz
    }
    
    function vec_add(v1, v2, vf) {
        delete vf ; vf[1] = v1[1]+v2[1] ; vf[2] = v1[2]+v2[2] ; vf[3] = v1[3]+v2[3]
    }
    
    function vec_sub(v1, v2, vf) {
        delete vf ; vf[1] = v1[1]-v2[1] ; vf[2] = v1[2]-v2[2] ; vf[3] = v1[3]-v2[3]
    }
    
    function vec_cross(v1, v2, vf) {
        delete vf
        vf[1] = v1[2]*v2[3] - v1[3]*v2[2] 
        vf[2] = v1[3]*v2[1] - v1[1]*v2[3]
        vf[3] = v1[1]*v2[2] - v1[2]*v2[1]
    }
    
    function vec_scale(vi, scalar, vf) {
        delete vf
        vf[1] = scalar * vi[1]
        vf[2] = scalar * vi[2]
        vf[3] = scalar * vi[3]
    }
    
    function vec_mag(v,    a_sq, b_sq, c_sq) {
        a_sq = v[1] * v[1]
        b_sq = v[2] * v[2]
        c_sq = v[3] * v[3]
        return sqrt( a_sq + b_sq + c_sq )
    }
    
    function vec_norm(vi, vf,    mag) {
        delete vf ; mag = vec_mag(vi) ; vec_scale(vi, 1/mag, vf)
    }
    
    function expand_range(res,    a, b, i, j, n, m, ch, range) {
        n = split(res, a) 
        for (i=1; i<=n; i++) { 
            ch = a[i]; gsub(/[^A-Z]/, "", ch)
            gsub(/[A-Z]/, "", a[i])
            m = split(a[i], b, "-")
            for (j=b[1]; j<=b[m]; j++) {
                range = range == "" ? ch j : range " " ch j
            }
        }
        return range
    }
    # }}}
'

# Calculate scaffold scores
echo "Calculating scaffold scores for ${#inpdbs[@]} pdbs..."
gawk -i inplace -f <(echo "$gawk_script") ${inpdbs[@]}

# Report
awk '
$1~/^('"${mets// /|}"')/ {
    # f = FILENAME ; sub(/^.*\//, "", f) ; sub(/\..*$/, "", f) ; print f, $0
    print $0
}' ${inpdbs[@]}
