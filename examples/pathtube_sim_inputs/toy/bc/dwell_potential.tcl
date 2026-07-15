# dwell_v5: variable-width channel + DEEP trap. WIDE soft channel at x=-0.9
# (kperp 0.9) and STIFF narrow channel elsewhere (kperp 7); DEEP off-path trap
# at (x=+0.9, y=1.15), depth 9, behind a small guard wall. No single fixed z works:
# tight over-confines the wide soft channel (F too HIGH at s~0.34), loose leaks the
# deep trap (F too LOW at s~0.66), adaptive (per-s width) tracks the truth at both.
set atom1 1; set V_scale 1.0; set z_k 100.0
addatom $atom1
proc Vpot {x y} {
  set U [expr {2.5*(1.0-($x/2.0)*($x/2.0))*(1.0-($x/2.0)*($x/2.0)) + 0.4*$x}]
  set fw [expr {exp(-(($x+0.9)*($x+0.9))/0.45)}]
  set kperp [expr {7.0 - 5.0*$fw}]
  set Vc [expr {0.5*$kperp*$y*$y}]
  set ft [expr {exp(-(($x-0.9)*($x-0.9))/0.10)}]
  set trap [expr {$ft*(1.6*exp(-(($y-0.55)*($y-0.55))/0.07) - 9.0*exp(-(($y-1.15)*($y-1.15))/0.05))}]
  set ay [expr {abs($y)}]
  set Vo [expr {$ay>1.75 ? 40.0*($ay-1.75)*($ay-1.75) : 0.0}]
  return [expr {$U + $Vc + $trap + $Vo}]
}
proc calcforces {} {
  global atom1 V_scale z_k
  loadcoords coords
  set r $coords($atom1); set x [lindex $r 0]; set y [lindex $r 1]; set z [lindex $r 2]
  set h 1.0e-4
  set gx [expr {([Vpot [expr {$x+$h}] $y]-[Vpot [expr {$x-$h}] $y])/(2.0*$h)}]
  set gy [expr {([Vpot $x [expr {$y+$h}]]-[Vpot $x [expr {$y-$h}]])/(2.0*$h)}]
  addforce $atom1 [list [expr {-$V_scale*$gx}] [expr {-$V_scale*$gy}] [expr {-$z_k*$z}]]
  return
}
