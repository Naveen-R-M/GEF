puts "Raw arguments received: '$argv'"
puts "Number of arguments: [llength $argv]"

set pdb_file [lindex $argv 0]
set start_res [lindex $argv 1]
set end_res [lindex $argv 2]
set protomers [lindex $argv 3]
set protomerstwo [lindex $argv 4]

puts "PDB File: \"$pdb_file\""
puts "Residue Start: \"$start_res\""
puts "Residue End: \"$end_res\""
puts "Protomers: \"$protomers\""
puts "Protomerstwo: \"$protomerstwo\""

set file_X [open "GEF_CHA_X.dat" a]
set file_Y [open "GEF_CHA_Y.dat" a]
set file_Z [open "GEF_CHA_Z.dat" a]

mol new $pdb_file first 0 last -1 step 1 waitfor all

set nf [molinfo top get numframes]
puts nf
set n [expr $nf]

for {set r $start_res} {$r < $end_res} {incr r} {

    set tot_atom_X 0
    set tot_atomp_Y 0
    set tot_atomn_Y 0
    set tot_atomp_Z 0
    set tot_atomn_Z 0

    set last_cr {0.0 0.0 0.0}

    for {set i 0} {$i < $n} {incr i} {

        set all [atomselect top all frame $i]
        set prot [atomselect top "protein" frame $i]
        set cen0 [measure center $prot]
        set ceninv [vecinvert $cen0]
        $all moveby $ceninv
        set cen [measure center $prot]

        set res1 [atomselect top "(segid $protomers or segid $protomerstwo) and resid $r and noh" frame $i]
        if {[$res1 num] == 0} {
            puts "WARNING: Empty selection for resid $r in frame $i (res1)"
            if {[info exists last_cr]} {
                set cr $last_cr
            } else {
                set cr {0.0 0.0 0.0}
            }
        } else {
            set cr [measure center $res1]
            set last_cr $cr
        }

        set vec [vecsub $cr $cen]
        set nvec [vecnorm $vec]
        $all move [transvecinv $nvec]

        set res2 [atomselect top "(segid $protomers or segid $protomerstwo) and resid $r and noh" frame $i]
        if {[$res2 num] == 0} {
            puts "WARNING: Empty selection for resid $r in frame $i (res2)"
            if {[info exists last_cr]} {
                set cr $last_cr
            } else {
                set cr {0.0 0.0 0.0}
            }
        } else {
            set cr [measure center $res2]
            set last_cr $cr
        }

        set mcr [vecinvert $cr]
        $all move [transoffset $mcr]

        # Calculations for X
        set bar_X [atomselect top "not protein and noh and (y**2 + z**2 < 9) and x>0 and x<25" frame $i]
        incr tot_atom_X [$bar_X num]

        # Calculations for Y
        set barp_Y [atomselect top "not protein and noh and (x**2 + z**2 < 9) and y>0 and y<25" frame $i]
        set barn_Y [atomselect top "not protein and noh and (x**2 + z**2 < 9) and y<0 and y>-25" frame $i]
        incr tot_atomp_Y [$barp_Y num]
        incr tot_atomn_Y [$barn_Y num]

        # Calculations for Z
        set barp_Z [atomselect top "not protein and noh and (x**2 + y**2 < 9) and z>0 and z<25" frame $i]
        set barn_Z [atomselect top "not protein and noh and (x**2 + y**2 < 9) and z<0 and z>-25" frame $i]
        incr tot_atomp_Z [$barp_Z num]
        incr tot_atomn_Z [$barn_Z num]

        # Cleanup
        $all delete
        $prot delete
        $res1 delete
        $res2 delete
        $bar_X delete
        $barp_Y delete
        $barn_Y delete
        $barp_Z delete
        $barn_Z delete

    }

    # Write to X
    if {$tot_atom_X == 0} {
        set result_X 0.0
    } else {
        set result_X [expr double($tot_atom_X) / $n]
    }
    puts $file_X [format "%d\t%0.3f" $r $result_X]

    # Write to Y
    if {$tot_atomp_Y == 0 && $tot_atomn_Y == 0} {
        set result_Y 0.0
    } else {
        if {$tot_atomp_Y >= $tot_atomn_Y} {
            set result_Y [expr double($tot_atomp_Y) / $n]
        } else {
            set result_Y [expr double($tot_atomn_Y) / $n]
        }
    }
    puts $file_Y [format "%d\t%0.3f" $r $result_Y]

    # Write to Z
    if {$tot_atomp_Z == 0 && $tot_atomn_Z == 0} {
        set result_Z 0.0
    } else {
        if {$tot_atomp_Z >= $tot_atomn_Z} {
            set result_Z [expr double($tot_atomp_Z) / $n]
        } else {
            set result_Z [expr double($tot_atomn_Z) / $n]
        }
    }
    puts $file_Z [format "%d\t%0.3f" $r $result_Z]

}

close $file_X
close $file_Y
close $file_Z

exit
