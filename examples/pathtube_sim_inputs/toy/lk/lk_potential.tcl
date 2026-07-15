# tclForces: "lake" V(x,y) + harmonic z->0 restraint.
# Matches legacy/test_lake_pathtube.py:V_lk (V_scale=1.0).
#
#   V(x,y) = V_A + V_B + V_lake + V_neck + V_conf
#   V_A,B  = -3 exp(-((x +/- 2)^2 + y^2) / 0.20)
#   V_lake = -2 exp(-((x^2 + y^2)/0.36)^4)        # quartic flat-bottom
#   V_neck = -1.5 exp(-y^2 / 0.02) * (exp(-(x+1)^2/0.30) + exp(-(x-1)^2/0.30))
#   V_conf =  0.05 (x^4 + y^4)

set atom1   1
set V_scale 1.0
set z_k     100.0

# Constants matching the Python sandbox.
set BD  3.0      ;# basin depth
set BS  0.20     ;# basin Gaussian width^2
set BX  2.0      ;# basin centers at (+- BX, 0)

set LD  2.0      ;# lake depth
set LR2 0.36     ;# lake R^2
set LP  4        ;# quartic power

set ND  1.5      ;# neck depth
set NX  1.0      ;# neck centers at (+- NX, 0)
set NSX 0.30     ;# neck x-decay
set NSY 0.02     ;# neck y-decay (narrow channel)

set CK  0.05     ;# outer x^4 + y^4 wall

addatom $atom1

proc calcforces {} {
    global atom1 V_scale z_k
    global BD BS BX LD LR2 LP ND NX NSX NSY CK

    loadcoords coords
    set r  $coords($atom1)
    set x  [lindex $r 0]
    set y  [lindex $r 1]
    set z  [lindex $r 2]

    # ---- V_A, V_B (Gaussian basins) ----
    set xpB [expr {$x + $BX}]
    set xmB [expr {$x - $BX}]
    set VA  [expr {-$BD * exp(-($xpB*$xpB + $y*$y)/$BS)}]
    set VB  [expr {-$BD * exp(-($xmB*$xmB + $y*$y)/$BS)}]
    set gxA [expr {$VA * (-2.0 * $xpB / $BS)}]
    set gyA [expr {$VA * (-2.0 * $y   / $BS)}]
    set gxB [expr {$VB * (-2.0 * $xmB / $BS)}]
    set gyB [expr {$VB * (-2.0 * $y   / $BS)}]

    # ---- V_lake (quartic flat-bottom) ----
    set r2     [expr {$x*$x + $y*$y}]
    set base   [expr {$r2 / $LR2}]
    set basepm [expr {pow($base, $LP - 1)}]      ;# (r^2/R^2)^(p-1)
    set u      [expr {$basepm * $base}]          ;# (r^2/R^2)^p
    set VL     [expr {-$LD * exp(-$u)}]
    # dV/dx = -VL * p * base^(p-1) * (2x/R^2)
    set gxL    [expr {-$VL * $LP * $basepm * (2.0 * $x / $LR2)}]
    set gyL    [expr {-$VL * $LP * $basepm * (2.0 * $y / $LR2)}]

    # ---- V_neck (narrow channel attractors) ----
    set Gy   [expr {exp(-$y*$y / $NSY)}]
    set xpN  [expr {$x + $NX}]
    set xmN  [expr {$x - $NX}]
    set GxL  [expr {exp(-$xpN*$xpN / $NSX)}]
    set GxR  [expr {exp(-$xmN*$xmN / $NSX)}]
    set VN   [expr {-$ND * $Gy * ($GxL + $GxR)}]
    set gxN  [expr {-$ND * $Gy * (($GxL * (-2.0 * $xpN / $NSX))
                                + ($GxR * (-2.0 * $xmN / $NSX)))}]
    set gyN  [expr {$VN * (-2.0 * $y / $NSY)}]

    # ---- V_conf (x^4 + y^4) ----
    set gxC  [expr {4.0 * $CK * $x*$x*$x}]
    set gyC  [expr {4.0 * $CK * $y*$y*$y}]

    set gx [expr {$gxA + $gxB + $gxL + $gxN + $gxC}]
    set gy [expr {$gyA + $gyB + $gyL + $gyN + $gyC}]

    set fx [expr {-$V_scale * $gx}]
    set fy [expr {-$V_scale * $gy}]
    set fz [expr {-$z_k * $z}]

    addforce $atom1 [list $fx $fy $fz]
    return
}
