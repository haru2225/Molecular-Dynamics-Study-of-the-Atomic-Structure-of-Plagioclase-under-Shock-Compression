# Uniaxial-strain Hugoniostat: fix nphug with 'scalexz no scaleyz no' (the tilts xz and yz stay constant,
# so the cell is compressed along z only). All outputs are written in the job directory.
# Run for 30000 steps (120 ps); the Hugoniot point of the paper is the thermo row at 100 ps (step 25000).
# Auto-generated Shock60 Hugoniostat input
# Source template: Shock60/test-hug10.lj
units           metal
atom_style      charge
boundary        p p p

read_data       ../../../../structures/albite-data101     # Na=1, Al=2, Si=3, O=4

mass 1 22.98977
mass 2 26.981538
mass 3 28.0855
mass 4 15.9994

set type 1 charge 0.6
set type 2 charge 1.8
set type 3 charge 2.4
set type 4 charge -1.2

variable        rvdw equal 7.0
variable        potdir string ../../../../potentials/BMP
pair_style hybrid/overlay coul/dsf 0.2 12.0 table spline 10000 buck ${rvdw} nb3b/screened

pair_coeff * * coul/dsf

pair_coeff 3 4 table ${potdir}/Table_PMMCS-Si-O.dat albe ${rvdw}
pair_coeff 4 4 table ${potdir}/Table_PMMCS-O-O.dat  albe ${rvdw}
pair_coeff 1 4 table ${potdir}/Table_PMMCS-Na-O.dat albe ${rvdw}
pair_coeff 2 4 table ${potdir}/Table_PMMCS-Al-O.dat albe ${rvdw}

pair_coeff    3   3   buck  7.093669 0.975598 0.0
pair_coeff    3   2   buck  8.090830 0.521919 0.0
pair_coeff    2   2   buck  7.059690 0.919844 0.0

pair_coeff * * nb3b/screened ../../../../potentials/BMP/BMP.nb3b.shrm NULL NULL Si O

neighbor         2 bin
neigh_modify     every 1 delay 0 check yes
timestep 0.004

minimize 0  1.0e-8 10000 1000000

velocity all create 300 83948 mom yes rot no dist gaussian
fix 1 all npt temp 300 300 0.2 iso 0 0 2.0

thermo 5000
run 15000

unfix 1
reset_timestep 0
timestep 0.004
fix myhug all nphug temp 300 300 0.2 z 500000 500000 2.0 drag 1.0 scalexz no scaleyz no

variable dele equal f_myhug[1]
variable us equal f_myhug[2]
variable up equal f_myhug[3]
variable pzz equal pzz
variable tau equal 0.5*(pzz-0.5*(pxx+pyy))
variable time equal dt*step

group gNa type 1
group gAl type 2
group gSi type 3
group gO  type 4

compute msdAll all msd com yes
compute msdO   gO  msd com yes
compute msdSi  gSi msd com yes
compute msdAl  gAl msd com yes
compute msdNa  gNa msd com yes

variable Dall_2pt equal c_msdAll[4]/6/(step*dt+1.0e-6)

fix outO  gO  ave/time 100 10 1000 c_msdO[4]  file msd-O-50GPa-100k.dat
fix outSi gSi ave/time 100 10 1000 c_msdSi[4] file msd-Si-50GPa-100k.dat
fix outAl gAl ave/time 100 10 1000 c_msdAl[4] file msd-Al-50GPa-100k.dat
fix outNa gNa ave/time 100 10 1000 c_msdNa[4] file msd-Na-50GPa-100k.dat
fix outShock all ave/time 100 10 1000 v_time v_us v_up v_pzz v_tau file shock-state-50GPa-100k.dat

thermo 1000
thermo_style custom step temp pzz v_us v_up v_tau lz lx ly xy xz yz vol c_msdAll[4] v_Dall_2pt press pxx pyy pxy pxz pyz density pe

dump 1 all xyz 10000 albite-shock-50GPa-100k.xyz
dump 2 all custom 2500 albite-shock-50GPa-100k.lammpstrj id type q x y z vx vy vz
dump_modify 2 sort id
run 30000
print "UNIAX_DONE D_BMP_albite_50"
