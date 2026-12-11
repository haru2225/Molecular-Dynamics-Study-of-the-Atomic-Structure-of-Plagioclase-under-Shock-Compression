# Uniaxial-strain Hugoniostat: fix nphug with 'scalexz no scaleyz no' (the tilts xz and yz stay constant,
# so the cell is compressed along z only). All outputs are written in the job directory.
#l: 1LJ = 1angstrom; m: 1LJ = 16g; t: 0.025LJ = 1fs; T: 0.26LJ = 3000K; P: 1LJ = 160GPa; charge: 3.7947LJ = 1e
units           metal
atom_style      charge
boundary        p p p

read_restart ../ambient/ambient.restart


#------------------------------------------------------------------------------------------------------------------------------------------------------------

mass 1 22.98977  # Na+
mass 2 26.981538  # Al3+
mass 3 28.0855  # Si4+
mass 4 15.9994  # O2-

# -----------------------------
# SHIK/wolf potential for Na-Al-Si-O
# -----------------------------
# SHIK parameters are from:
# Sundararaman, Huang, Ispas, Kob, J. Chem. Phys. 150, 154505 (2019).
# Pair coefficients use A(eV), B(1/Angstrom), C(eV*Angstrom^6),
# D(eV*Angstrom^24), gamma_short, gamma_coul.

# SHIK cation charges: Na=0.6018, Al=1.6334, Si=1.7755 e.
# O charge is neutralized for NaAlSi3O8:
# -(qNa + qAl + 3*qSi) / 8 = -0.9452125 e.
set type 1 charge  0.6018000
set type 2 charge  1.6334000
set type 3 charge  1.7755000
set type 4 charge -0.9452125 # neutralized using actual atom counts

pair_style      shik/wolf 8.0 10.0

# type map: 1=Na, 2=Al, 3=Si, 4=O
pair_coeff      1 1 1476.9  3.4075 0.0    16800   0.2 0.2  # Na-Na
pair_coeff      1 2 0.0     1.0    0.0    0.0     0.2 0.2  # Na-Al short-range omitted
pair_coeff      1 3 495653  5.4151 0.0    16800   0.2 0.2  # Na-Si
pair_coeff      1 4 1127566 6.8986 40.562 16800   0.2 0.2  # Na-O
pair_coeff      2 2 1799.1  3.6778 100.0  16800   0.2 0.2  # Al-Al
pair_coeff      2 3 0.0     1.0    0.0    0.0     0.2 0.2  # Al-Si short-range omitted
pair_coeff      2 4 21740   5.3054 65.815 66      0.2 0.2  # Al-O
pair_coeff      3 3 2798.0  4.4073 0.0    3423204 0.2 0.2  # Si-Si
pair_coeff      3 4 23108   5.0979 139.70 66      0.2 0.2  # Si-O
pair_coeff      4 4 1120.5  2.8927 26.132 16800   0.2 0.2  # O-O

# neighbor lists
neighbor         2.0 bin
neigh_modify     every 1 delay 0 check yes
timestep 0.002
#-----------------------------------------------------------------------------------------------------------------------------------------------------------


timestep 0.002
reset_timestep 0
fix myhug all nphug temp 300 300 0.2 z 1000000 1000000 2.0 drag 1.0 scalexz no scaleyz no
thermo 50
thermo_style custom step time temp press pxx pyy pzz pe ke etotal lx ly lz xy xz yz vol density pxy pxz pyz
thermo_modify flush yes
restart 25000 checkpoint-a.restart checkpoint-b.restart
dump snap all custom 25000 albite-hug-SHIK-100GPa-uniax.lammpstrj id type x y z ix iy iz
dump_modify snap sort id
run 250000
write_data albite-hug-SHIK-100GPa-uniax_500ps.data nocoeff
write_restart at-500ps.restart
group msd_Na type 1
compute m_Na msd_Na msd com no average no
group msd_Al type 2
compute m_Al msd_Al msd com no average no
group msd_Si type 3
compute m_Si msd_Si msd com no average no
group msd_O type 4
compute m_O msd_O msd com no average no
variable elapsed equal (step-250000)*dt
fix msdout all ave/time 5 1 5 v_elapsed c_m_Na[1] c_m_Na[2] c_m_Na[3] c_m_Na[4] c_m_Al[1] c_m_Al[2] c_m_Al[3] c_m_Al[4] c_m_Si[1] c_m_Si[2] c_m_Si[3] c_m_Si[4] c_m_O[1] c_m_O[2] c_m_O[3] c_m_O[4] file msd.dat
thermo 5
run 2500
write_restart at-505ps.restart
write_data albite-hug-SHIK-100GPa-uniax_505ps.data nocoeff
print "UNIAX_DONE C_albite_100"
