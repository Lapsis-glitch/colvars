# tclForces: dual-channel "pinched waist" V(x,y) + harmonic z->0 restraint.
# Matches legacy/test_dual_channel_pathtube.py:V_dc (V_scale=1.0).
#
#   V = V_chan_u + V_chan_l + V_sep + V_A + V_B + V_conf_x + V_conf_y + V_extra
#
#   h(x)   = (0.12 + 0.48 sin^2(pi x / 2)) * envelope(x)
#   env(x) = max(0, 1 - x^2 / 4)
#   sigma^2 = 0.05 (constant)
#   V_chan_{u,l} = -2 exp(-(y -+ h(x))^2 / sigma^2)
#   V_sep        =  1.2 exp(-x^2/0.6) exp(-y^2/0.02)
#   V_A,B        = -2 exp(-((x +- 2)^2 + y^2)/0.20)
#   V_conf_x     =  0.5 max(0, x^2 - 4)^2
#   V_conf_y     =  0.2 y^4
#   V_extra      = sum of 4 Gaussians at (+-1, +-0.5) with depths
#                  [0.6, 1.6, 1.6, 0.6] (sigma^2 = 0.06)

set atom1   1
set V_scale 1.0
set z_k     100.0

set PI         3.14159265358979323846
set H_BASE_MIN 0.12
set H_BASE_AMP 0.48
set SIGMA2     0.05
set SEP_AMP    1.2
set SEP_SX     0.6
set SEP_SY     0.02
set BD         2.0
set BS         0.20
set CD         2.0
set CONF_X_K   0.5
set CONF_Y_K   0.2
set EXTRA_S    0.06

# Extra basins: list of {xc yc depth}.
set EXTRAS {
    {-1.0 -0.5 0.6}
    {-1.0  0.5 1.6}
    { 1.0 -0.5 1.6}
    { 1.0  0.5 0.6}
}

addatom $atom1

# helper: envelope(x) = (1 - x^2/4) if |x|<2 else 0
proc envelope {x} { if {$x*$x < 4.0} {return [expr {1.0 - $x*$x / 4.0}]} else {return 0.0} }
proc denvelope {x} { if {$x*$x < 4.0} {return [expr {-$x / 2.0}]} else {return 0.0} }

proc calcforces {} {
    global atom1 V_scale z_k PI
    global H_BASE_MIN H_BASE_AMP SIGMA2 SEP_AMP SEP_SX SEP_SY
    global BD BS CD CONF_X_K CONF_Y_K EXTRAS EXTRA_S

    loadcoords coords
    set r  $coords($atom1)
    set x  [lindex $r 0]
    set y  [lindex $r 1]
    set z  [lindex $r 2]

    # ---- h(x) and h'(x) ----
    set sin_  [expr {sin($PI * $x / 2.0)}]
    set sin2_ [expr {$sin_ * $sin_}]
    set base       [expr {$H_BASE_MIN + $H_BASE_AMP * $sin2_}]
    set base_d     [expr {$H_BASE_AMP * ($PI / 2.0) * sin($PI * $x)}]
    set env        [envelope $x]
    set env_d      [denvelope $x]
    set h          [expr {$base * $env}]
    set dh         [expr {$base_d * $env + $base * $env_d}]

    set inv_s2     [expr {1.0 / $SIGMA2}]

    # ---- V_chan_u, V_chan_l ----
    set yh_u [expr {$y - $h}]
    set yh_l [expr {$y + $h}]
    set Cu   [expr {-$CD * exp(-($yh_u*$yh_u) * $inv_s2)}]
    set Cl   [expr {-$CD * exp(-($yh_l*$yh_l) * $inv_s2)}]
    # ds2 = 0 -> drop the (yh^2 ds2 inv_s2^2) terms
    set dCu_dx [expr {$Cu * (2.0 * $yh_u * $dh * $inv_s2)}]
    set dCu_dy [expr {$Cu * (-2.0 * $yh_u * $inv_s2)}]
    set dCl_dx [expr {$Cl * (-2.0 * $yh_l * $dh * $inv_s2)}]
    set dCl_dy [expr {$Cl * (-2.0 * $yh_l * $inv_s2)}]

    # ---- V_sep ----
    set S    [expr {$SEP_AMP * exp(-($x*$x)/$SEP_SX) * exp(-($y*$y)/$SEP_SY)}]
    set dS_dx [expr {$S * (-2.0 * $x / $SEP_SX)}]
    set dS_dy [expr {$S * (-2.0 * $y / $SEP_SY)}]

    # ---- V_A, V_B ----
    set xpA  [expr {$x + 2.0}]
    set xmB  [expr {$x - 2.0}]
    set VA   [expr {-$BD * exp(-($xpA*$xpA + $y*$y)/$BS)}]
    set VB   [expr {-$BD * exp(-($xmB*$xmB + $y*$y)/$BS)}]
    set dVA_dx [expr {$VA * (-2.0 * $xpA / $BS)}]
    set dVA_dy [expr {$VA * (-2.0 * $y   / $BS)}]
    set dVB_dx [expr {$VB * (-2.0 * $xmB / $BS)}]
    set dVB_dy [expr {$VB * (-2.0 * $y   / $BS)}]

    # ---- V_conf_x, V_conf_y ----
    if {$x*$x > 4.0} {
        set dVcx_dx [expr {2.0 * $CONF_X_K * 2.0 * $x * ($x*$x - 4.0)}]
    } else {
        set dVcx_dx 0.0
    }
    set dVcy_dy [expr {4.0 * $CONF_Y_K * $y*$y*$y}]

    # ---- V_extra (4 Gaussians) ----
    set dVe_dx 0.0
    set dVe_dy 0.0
    foreach E $EXTRAS {
        set xc [lindex $E 0]
        set yc [lindex $E 1]
        set d  [lindex $E 2]
        set dx [expr {$x - $xc}]
        set dy [expr {$y - $yc}]
        set Ve [expr {(-$d) * exp(-($dx*$dx + $dy*$dy)/$EXTRA_S)}]
        set dVe_dx [expr {$dVe_dx + $Ve * (-2.0 * $dx / $EXTRA_S)}]
        set dVe_dy [expr {$dVe_dy + $Ve * (-2.0 * $dy / $EXTRA_S)}]
    }

    set gx [expr {$dCu_dx + $dCl_dx + $dS_dx + $dVA_dx + $dVB_dx + $dVcx_dx + $dVe_dx}]
    set gy [expr {$dCu_dy + $dCl_dy + $dS_dy + $dVA_dy + $dVB_dy + $dVcy_dy + $dVe_dy}]

    set fx [expr {-$V_scale * $gx}]
    set fy [expr {-$V_scale * $gy}]
    set fz [expr {-$z_k * $z}]

    addforce $atom1 [list $fx $fy $fz]
    return
}
