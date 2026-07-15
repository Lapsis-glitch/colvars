import MDAnalysis as mda


u = mda.Universe("vacuum.psf", "pcv_frame3.pdb")

heavy = u.select_atoms("not (name H*)")
H = u.select_atoms("name H*")
print(u.angles)
print(H.indices)
print(heavy.angles.indices)
