# phosphorylate.tcl
# Phosphorylate the target residue in ONE PDB file and build the dry-system
# PSF/PDB pair for implicit-solvent NAMD.
#
# Usage:
#   vmd -dispdev text -e phosphorylate.tcl -args <input_pdb> <resid> [donor_pdb]
#   Run from inside the pose folder: all outputs are written to the current
#   folder, and the topology directory toppar/ is expected one level up.
#
# Checks:
#   - the input file exists
#   - the residue exists in the file
#   - the residue is TYR (only tyrosine can be phosphorylated here)
#
# Phosphate handling for every TYR <resid> in the file:
#   - if the TYR already carries the CHARMM-GUI phosphate atoms
#     (P1 O2 O3 O4), they are renamed to the CHARMM PTR names
#     (P O1P O2P O3P) and the residue is renamed PTR.
#   - otherwise the phosphate group is GRAFTED from <donor_pdb>: the donor's
#     TYR/PTR ring (OH CZ CE1) is rigidly fitted onto the input TYR ring per
#     chain, and the donor's phosphate coordinates are transformed into the
#     input frame. Without a donor the script stops with a warning.
#   - if the residue is already PTR, no conversion is done: the input is
#     passed to psfgen as-is.
#
# psfgen:
#   one segment per chain found in the file; missing atoms (the PTR H3T
#   proton, any missing hydrogens) are filled by guesscoord.
#
# Output (current folder, the pose folder):
#   phos_<input_name>.psf   and   phos_<input_name>.pdb
#
# The topology directory "toppar" is expected one level up (../toppar).

package require psfgen

if {[llength $argv] < 2 || [llength $argv] > 3} {
    puts "Usage: vmd -dispdev text -e phosphorylate.tcl -args <input_pdb> <resid> \[donor_pdb\]"
    puts "  <input_pdb>  PDB file to process"
    puts "  <resid>      residue number to phosphorylate, e.g. 699"
    puts "  [donor_pdb]  optional: phosphorylated donor for grafting the phosphate"
    quit
}

set input_pdb  [lindex $argv 0]
set phos_resid [lindex $argv 1]
set donor_pdb  ""
if {[llength $argv] == 3} { set donor_pdb [lindex $argv 2] }

set out_dir    "."
# find the topology directory: it may be one or more levels up, depending
# on how deep the pose folder is nested
set toppar ""
foreach cand {../toppar ../../toppar ../../../toppar ../../../../toppar} {
    if {[file exists "$cand/top_all36_prot.rtf"]} {
        set toppar $cand
        break
    }
}
if {$toppar eq ""} {
    puts "ERROR: topology directory toppar/ not found (looked up to 4 levels)"
    quit
}
set prot_rtf   "$toppar/top_all36_prot.rtf"
set na_rtf     "$toppar/top_all36_na.rtf"
set ptr_str    "$toppar/stream/prot/toppar_all36_prot_na_combined.str"

foreach f [list $input_pdb $prot_rtf $na_rtf $ptr_str] {
    if {![file exists $f]} {
        puts "ERROR: file not found: $f"
        quit
    }
}
if {$donor_pdb ne "" && ![file exists $donor_pdb]} {
    puts "ERROR: donor file not found: $donor_pdb"
    quit
}

set base     [file rootname [file tail $input_pdb]]
set out_psf  "$out_dir/phos_${base}.psf"
set out_pdb  "$out_dir/phos_${base}.pdb"

# ----------------------------------------------------------------------
# small vector helpers (points are {x y z} lists)
# ----------------------------------------------------------------------
proc vsub {u v} {
    list [expr {[lindex $u 0]-[lindex $v 0]}] \
         [expr {[lindex $u 1]-[lindex $v 1]}] \
         [expr {[lindex $u 2]-[lindex $v 2]}]
}
proc vcross {u v} {
    list [expr {[lindex $u 1]*[lindex $v 2]-[lindex $u 2]*[lindex $v 1]}] \
         [expr {[lindex $u 2]*[lindex $v 0]-[lindex $u 0]*[lindex $v 2]}] \
         [expr {[lindex $u 0]*[lindex $v 1]-[lindex $u 1]*[lindex $v 0]}]
}
proc vdot {u v} {
    expr {[lindex $u 0]*[lindex $v 0]+[lindex $u 1]*[lindex $v 1]+[lindex $u 2]*[lindex $v 2]}
}
proc vnorm {u} { expr {sqrt([vdot $u $u])} }
proc vscale {u s} {
    list [expr {[lindex $u 0]*$s}] [expr {[lindex $u 1]*$s}] [expr {[lindex $u 2]*$s}]
}
proc vunit {u} {
    set n [vnorm $u]
    if {$n < 1e-9} { return -code error "degenerate vector in triad fit" }
    return [vscale $u [expr {1.0/$n}]]
}

# orthonormal frame from a triad of points
proc triad_frame {p1 p2 p3} {
    set e1 [vunit [vsub $p2 $p1]]
    set e2 [vunit [vcross [vsub $p3 $p1] $e1]]
    set e3 [vcross $e1 $e2]
    return [list $e1 $e2 $e3]
}

# R = A * B^T  where A, B are frames (lists of 3 column vectors);
# returns R as a flat list of 9 elements (row-major)
proc mat_transpose_mult {A B} {
    set R {}
    for {set i 0} {$i < 3} {incr i} {
        for {set j 0} {$j < 3} {incr j} {
            set s 0.0
            for {set k 0} {$k < 3} {incr k} {
                set s [expr {$s + [lindex [lindex $A $k] $i] * [lindex [lindex $B $k] $j]}]
            }
            lappend R $s
        }
    }
    return $R
}

# y = R*x + t
proc apply_rt {R t x} {
    set y {}
    for {set i 0} {$i < 3} {incr i} {
        set s [lindex $t $i]
        for {set k 0} {$k < 3} {incr k} {
            set s [expr {$s + [lindex $R [expr {3*$i+$k}]] * [lindex $x $k]}]
        }
        lappend y $s
    }
    return $y
}

# y = R^T * (x - t)   (inverse transform)
proc apply_rt_inv {R t x} {
    set y {}
    for {set i 0} {$i < 3} {incr i} {
        set s 0.0
        for {set k 0} {$k < 3} {incr k} {
            set s [expr {$s + [lindex $R [expr {3*$k+$i}]] * ([lindex $x $k] - [lindex $t $k])}]
        }
        lappend y $s
    }
    return $y
}

# rigid fit of triad (a1,a2,a3) onto (b1,b2,b3): R*a + t ~= b
proc triad_fit {a1 a2 a3 b1 b2 b3} {
    set A [triad_frame $a1 $a2 $a3]
    set B [triad_frame $b1 $b2 $b3]
    set R [mat_transpose_mult $B $A]
    set t [vsub $b1 [apply_rt $R {0.0 0.0 0.0} $a1]]
    return [list $R $t]
}

# ----------------------------------------------------------------------
# graft_phosphate: copy the phosphate coordinates from the donor onto the
# TYR ring of each chain of the input, using the donor as rigid template
# ----------------------------------------------------------------------
proc graft_phosphate {input_pdb donor_pdb phos_resid out_pdb} {
    # atom lookup maps: chain|resid|name -> {x y z}
    set ikeys {}
    set dkeys {}

    # read input: keep all lines, note max serial, collect atoms of the target,
    # and remember one template ATOM line per chain for building grafted lines
    set lines {}
    set maxserial 0
    array set tpl_line {}
    array set lastidx {}
    set idx -1
    set in [open $input_pdb r]
    while {[gets $in line] >= 0} {
        lappend lines $line
        incr idx
        set rec [string range $line 0 5]
        if {$rec ne "ATOM  " && $rec ne "HETATM"} { continue }
        set serial [string trim [string range $line 6 10]]
        if {$serial ne "" && $serial > $maxserial} { set maxserial $serial }
        set chain  [string trim [string range $line 21 21]]
        set resid  [string trim [string range $line 22 25]]
        set name   [string trim [string range $line 12 15]]
        set coords [list [expr [string range $line 30 37]] [expr [string range $line 38 45]] [expr [string range $line 46 53]]]
        lappend ikeys "$chain|$resid|$name" $coords
        if {$resid == $phos_resid} {
            set lastidx($chain) $idx
            if {![info exists tpl_line($chain)]} { set tpl_line($chain) $line }
        }
    }
    close $in

    # read donor atoms
    set in [open $donor_pdb r]
    while {[gets $in line] >= 0} {
        set rec [string range $line 0 5]
        if {$rec ne "ATOM  " && $rec ne "HETATM"} { continue }
        set chain  [string trim [string range $line 21 21]]
        set resid  [string trim [string range $line 22 25]]
        set name   [string trim [string range $line 12 15]]
        set coords [list [expr [string range $line 30 37]] [expr [string range $line 38 45]] [expr [string range $line 46 53]]]
        lappend dkeys "$chain|$resid|$name" $coords
    }
    close $in

    proc mapget {keys k} {
        set i [lsearch -exact $keys $k]
        if {$i < 0} { return -code error "missing key $k" }
        return [lindex $keys [expr {$i+1}]]
    }

    # chains of the input that contain the target TYR
    set chains {}
    set n [llength $ikeys]
    for {set i 0} {$i < $n} {incr i 2} {
        set k [lindex $ikeys $i]
        if {[string match "*|$phos_resid|*" $k]} {
            set c [lindex [split $k "|"] 0]
            if {[lsearch -exact $chains $c] == -1} { lappend chains $c }
        }
    }
    if {[llength $chains] == 0} {
        return -code error "no target residue $phos_resid found in input"
    }

    # donor chains that have the target residue
    set dchains {}
    set n [llength $dkeys]
    for {set i 0} {$i < $n} {incr i 2} {
        set k [lindex $dkeys $i]
        if {[string match "*|$phos_resid|*" $k]} {
            set c [lindex [split $k "|"] 0]
            if {[lsearch -exact $dchains $c] == -1} { lappend dchains $c }
        }
    }
    if {[llength $dchains] == 0} {
        return -code error "donor has no residue $phos_resid"
    }

    # grafted coordinates per input chain: list of {chain name coords}
    set grafted {}
    foreach c $chains {
        # donor chain: same id if possible, else the first available
        set dc ""
        if {[lsearch -exact $dchains $c] != -1} {
            set dc $c
        } else {
            set dc [lindex $dchains 0]
        }

        # ring triads (input -> donor)
        set a1 [mapget $ikeys "$c|$phos_resid|OH"]
        set a2 [mapget $ikeys "$c|$phos_resid|CZ"]
        set a3 [mapget $ikeys "$c|$phos_resid|CE1"]
        set b1 [mapget $dkeys "$dc|$phos_resid|OH"]
        set b2 [mapget $dkeys "$dc|$phos_resid|CZ"]
        set b3 [mapget $dkeys "$dc|$phos_resid|CE1"]

        set fit [triad_fit $a1 $a2 $a3 $b1 $b2 $b3]
        set R [lindex $fit 0]
        set t [lindex $fit 1]

        # input atom names at the target residue of this chain
        set inames {}
        set m [llength $ikeys]
        for {set j 0} {$j < $m} {incr j 2} {
            set k [lindex $ikeys $j]
            if {[string match "$c|$phos_resid|*" $k]} {
                lappend inames [lindex [split $k "|"] 2]
            }
        }

        # graft every donor atom of the target residue that the input lacks
        # (phosphate + missing hydrogens); donor names are mapped to the
        # CHARMM-GUI style (P1 O2 O3 O4) which the conversion step renames
        set phos_found 0
        set m [llength $dkeys]
        for {set j 0} {$j < $m} {incr j 2} {
            set k [lindex $dkeys $j]
            if {![string match "$dc|$phos_resid|*" $k]} { continue }
            set dname [lindex [split $k "|"] 2]
            if {[lsearch -exact $inames $dname] != -1} { continue }
            set gname $dname
            switch -- $dname {
                "P"   { set gname "P1"; incr phos_found }
                "O1P" { set gname "O2";  incr phos_found }
                "O2P" { set gname "O3";  incr phos_found }
                "O3P" { set gname "O4";  incr phos_found }
                "P1" - "O2" - "O3" - "O4" { incr phos_found }
            }
            if {$gname eq "H3T"} { continue }  ;# psfgen guesscoord adds H3T
            set p [mapget $dkeys $k]
            lappend grafted $c $gname [apply_rt_inv $R $t $p]
        }
        if {$phos_found < 4} {
            return -code error "donor chain $dc lacks the full phosphate group"
        }
    }

    # write the input lines; insert each chain's grafted atoms right after
    # the last atom of its target residue (psfgen reads residues in order)
    set out [open $out_pdb w]
    set nlines [llength $lines]
    for {set i 0} {$i < $nlines} {incr i} {
        puts $out [lindex $lines $i]
        foreach c [array names lastidx] {
            if {$lastidx($c) != $i} { continue }
            set m [llength $grafted]
            for {set j 0} {$j < $m} {incr j 3} {
                if {[lindex $grafted $j] != $c} { continue }
                set name [lindex $grafted [expr {$j+1}]]
                set p    [lindex $grafted [expr {$j+2}]]
                incr maxserial
                set elem " O"
                if {$name eq "P1"} { set elem " P" }
                # template line: the remembered ATOM line of this chain
                if {![info exists tpl_line($c)]} {
                    return -code error "no template line for chain $c"
                }
                set tpl $tpl_line($c)
                # rebuild the line: serial, atom name, coordinates, element
                set newline $tpl
                set newline [string range $newline 0 5][format "%5d" $maxserial][string range $newline 11 end]
                set newline [string range $newline 0 11][format " %-3s" $name][string range $newline 16 end]
                set newline [string range $newline 0 29][format "%8.3f%8.3f%8.3f" [lindex $p 0] [lindex $p 1] [lindex $p 2]][string range $newline 54 end]
                set newline [string range $newline 0 75]$elem[string range $newline 78 end]
                puts $out $newline
            }
        }
    }
    puts $out "END"
    close $out
    puts "Grafted phosphate onto chains: $chains"
}

# ----------------------------------------------------------------------
# step 1: check the input
# ----------------------------------------------------------------------
set found 0
set resname ""
set has_phos 0
set already_phos 0
set in [open $input_pdb r]
while {[gets $in line] >= 0} {
    set rec [string range $line 0 5]
    if {$rec ne "ATOM  " && $rec ne "HETATM"} { continue }
    if {[string trim [string range $line 22 25]] != $phos_resid} { continue }
    set found 1
    set resname [string trim [string range $line 17 19]]
    if {[string trim [string range $line 12 15]] == "P1"} { set has_phos 1 }
}
close $in

if {!$found} {
    puts "ERROR: residue $phos_resid not found in $input_pdb"
    quit
}
if {$resname == "PTR"} {
    set already_phos 1
} elseif {$resname != "TYR"} {
    puts "ERROR: residue $phos_resid is $resname, not TYR or PTR - cannot be phosphorylated"
    quit
}

set src_pdb $input_pdb
if {!$has_phos && !$already_phos} {
    if {$donor_pdb eq ""} {
        puts "WARNING: TYR $phos_resid has no phosphate atoms and no donor was given"
        puts "         pass a donor PDB as 3rd argument to graft the phosphate"
        quit
    }
    puts "TYR $phos_resid has no phosphate atoms - grafting from donor: $donor_pdb"
    set grafted_pdb "$out_dir/phos_${base}_grafted.pdb"
    if {[catch {graft_phosphate $input_pdb $donor_pdb $phos_resid $grafted_pdb} err]} {
        puts "ERROR: grafting failed: $err"
        quit
    }
    set src_pdb $grafted_pdb
}

# ----------------------------------------------------------------------
# step 2: convert every TYR <resid> atom to PTR (keep coordinates);
#         already-PTR inputs are used as-is
# ----------------------------------------------------------------------
set ptr_input "$out_dir/phos_${base}_ptr_input.pdb"
if {$already_phos} {
    puts "Residue $phos_resid is already PTR - skipping conversion"
    set ptr_input $input_pdb
} else {
set count 0
set in  [open $src_pdb r]
set out [open $ptr_input w]
while {[gets $in line] >= 0} {
    set rec [string range $line 0 5]
    if {$rec eq "ATOM  " || $rec eq "HETATM"} {
        set resid   [string trim [string range $line 22 25]]
        set resname [string trim [string range $line 17 19]]
        set atom    [string trim [string range $line 12 15]]

        if {$resid == $phos_resid && $resname == "TYR"} {
            switch -- $atom {
                "P1" { set atom "P" }
                "O2" { set atom "O1P" }
                "O3" { set atom "O2P" }
                "O4" { set atom "O3P" }
            }
            set line "[string range $line 0 16]PTR[string range $line 20 end]"
            set line "[string range $line 0 11][format " %-3s" $atom][string range $line 16 end]"
            incr count
        }
    }
    puts $out $line
}
close $in
puts $out "END"
close $out
puts "Converted $count atoms of TYR $phos_resid to PTR"
}

# ----------------------------------------------------------------------
# step 3: psfgen - one segment per chain, fill missing atoms
# ----------------------------------------------------------------------
resetpsf
topology $prot_rtf
topology $na_rtf
topology $ptr_str

pdbalias residue HIS HSE
pdbalias atom ILE CD1 CD

set chains {}
set in [open $ptr_input r]
while {[gets $in line] >= 0} {
    set rec [string range $line 0 5]
    if {$rec ne "ATOM  " && $rec ne "HETATM"} { continue }
    set chain [string trim [string range $line 21 21]]
    if {[lsearch -exact $chains $chain] == -1} { lappend chains $chain }
}
close $in
puts "Chains found: $chains"

foreach seg $chains {
    set chain_pdb "$out_dir/phos_${base}_chain_${seg}.pdb"
    set in  [open $ptr_input r]
    set out [open $chain_pdb w]
    while {[gets $in line] >= 0} {
        set rec [string range $line 0 5]
        if {$rec ne "ATOM  " && $rec ne "HETATM"} { continue }
        if {[string trim [string range $line 21 21]] == $seg} {
            puts $out $line
        }
    }
    close $in
    puts $out "END"
    close $out

    segment $seg {
        pdb $chain_pdb
    }
    coordpdb $chain_pdb $seg
}

guesscoord

writepsf $out_psf
writepdb $out_pdb

puts "OK: wrote $out_psf and $out_pdb"
quit
