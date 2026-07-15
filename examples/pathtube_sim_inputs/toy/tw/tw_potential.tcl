# tclForces: BCD triple-well V(x,y) + harmonic z->0 restraint.
# Matches legacy/test_triple_well_pathtube.py:V_tw (V_scale=1.0).
#
#   V(x,y) = 3*exp(-x^2 - (y - 1/3)^2)
#          - 3*exp(-x^2 - (y - 5/3)^2)
#          - 5*exp(-(x - 1)^2 - y^2)
#          - 5*exp(-(x + 1)^2 - y^2)
#          + 0.2 x^4 + 0.2 (y - 1/3)^4

set atom1   1
set V_scale 1.0
set z_k     100.0

addatom $atom1

proc calcforces {} {
    global atom1 V_scale z_k

    loadcoords coords
    set r  $coords($atom1)
    set x  [lindex $r 0]
    set y  [lindex $r 1]
    set z  [lindex $r 2]

    set ym13 [expr {$y - 1.0/3.0}]
    set ym53 [expr {$y - 5.0/3.0}]
    set xm1  [expr {$x - 1.0}]
    set xp1  [expr {$x + 1.0}]

    set e1 [expr {exp(-$x*$x - $ym13*$ym13)}]
    set e2 [expr {exp(-$x*$x - $ym53*$ym53)}]
    set e3 [expr {exp(-$xm1*$xm1 - $y*$y)}]
    set e4 [expr {exp(-$xp1*$xp1 - $y*$y)}]

    # Python grad_V_tw:
    #   gx = -6 x e1 + 6 x e2 + 10 (x-1) e3 + 10 (x+1) e4 + 0.8 x^3
    #   gy = -6 (y-1/3) e1 + 6 (y-5/3) e2 + 10 y e3 + 10 y e4 + 0.8 (y-1/3)^3
    set gx [expr {-6.0*$x*$e1 + 6.0*$x*$e2
                  + 10.0*$xm1*$e3 + 10.0*$xp1*$e4
                  + 0.8*$x*$x*$x}]
    set gy [expr {-6.0*$ym13*$e1 + 6.0*$ym53*$e2
                  + 10.0*$y*$e3 + 10.0*$y*$e4
                  + 0.8*$ym13*$ym13*$ym13}]

    set fx [expr {-$V_scale * $gx}]
    set fy [expr {-$V_scale * $gy}]
    set fz [expr {-$z_k * $z}]

    addforce $atom1 [list $fx $fy $fz]
    return
}
