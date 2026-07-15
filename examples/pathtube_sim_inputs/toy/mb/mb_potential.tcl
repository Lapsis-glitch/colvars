# tclForces script: apply Muller-Brown V(x,y) + a strong z-restraint
# (so the dynamics stay in the (x,y) plane). Matches the Python sandbox
# definition at legacy/test_mueller_brown_pathtube.py:25-49 exactly.

set atom1     1
set V_scale   0.04          ;# matches Python V_mb(scale=0.04)
set z_k       100.0          ;# 2D constraint: harmonic restraint pulling z -> 0

# MB Gaussians: arrays of 4 coefficients
set MB_A  {-200.0 -100.0 -170.0  15.0}
set MB_a  {  -1.0   -1.0   -6.5   0.7}
set MB_b  {   0.0    0.0   11.0   0.6}
set MB_c  { -10.0  -10.0   -6.5   0.7}
set MB_x0 {   1.0    0.0   -0.5  -1.0}
set MB_y0 {   0.0    0.5    1.5   1.0}

addatom $atom1


proc calcforces {} {
    global atom1 V_scale z_k
    global MB_A MB_a MB_b MB_c MB_x0 MB_y0

    loadcoords coords
    set r  $coords($atom1)
    set x  [lindex $r 0]
    set y  [lindex $r 1]
    set z  [lindex $r 2]

    set fx 0.0
    set fy 0.0

    foreach A $MB_A a $MB_a b $MB_b c $MB_c x0 $MB_x0 y0 $MB_y0 {
        set dx [expr {$x - $x0}]
        set dy [expr {$y - $y0}]
        set e  [expr {$A * exp($a*$dx*$dx + $b*$dx*$dy + $c*$dy*$dy)}]
        # Python grad_V_mb: gx = scale * sum(e * (2*a*dx + b*dy))
        #                    gy = scale * sum(e * (b*dx + 2*c*dy))
        set fx [expr {$fx + $e * (2.0*$a*$dx + $b*$dy)}]
        set fy [expr {$fy + $e * ($b*$dx + 2.0*$c*$dy)}]
    }
    # Force = -grad(V).
    set fx [expr {-$V_scale * $fx}]
    set fy [expr {-$V_scale * $fy}]
    # 2D plane restraint on z.
    set fz [expr {-$z_k * $z}]

    addforce $atom1 [list $fx $fy $fz]
    return
}
