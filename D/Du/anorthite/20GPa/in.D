# Uniaxial-strain Hugoniostat: fix nphug with 'scalexz no scaleyz no' (the tilts xz and yz stay constant,
# so the cell is compressed along z only). All outputs are written in the job directory.
# Shock Hugoniostat input for anorthite using Du rigid-ion potential
# Pressure target: 20 GPa = 200000 bar in LAMMPS metal units
# atom types: 1=Ca, 2=Al, 3=Si, 4=O

units           metal
atom_style      charge
boundary        p p p

read_data       ../../../../structures/data-anorthite

mass 1 40.078000  # Ca
mass 2 26.981538  # Al
mass 3 28.0855    # Si
mass 4 15.9994    # O

# Du formal charges: Na=+0.6, Ca=+1.2, Al=+1.8, Si=+2.4, O=-1.2 e.
set type 1 charge   1.2
set type 2 charge   1.8
set type 3 charge   2.4
set type 4 charge  -1.2

variable du_table string ../../../../potentials/Du/du_short.table
variable rcoul equal 10.0

pair_style      hybrid/overlay coul/long ${rcoul} table spline 10000
kspace_style    pppm 1.0e-5

# type map: 1=Ca, 2=Al, 3=Si, 4=O
pair_coeff      * * coul/long
pair_coeff      1 4 table ${du_table} CaO ${rcoul}  # Ca-O
pair_coeff      2 4 table ${du_table} AlO ${rcoul}  # Al-O
pair_coeff      3 4 table ${du_table} SiO ${rcoul}  # Si-O
pair_coeff      4 4 table ${du_table} OO  ${rcoul}  # O-O

neighbor        2.0 bin
neigh_modify    every 1 delay 0 check yes
timestep        0.005

minimize        0 1.0e-8 10000 1000000

velocity        all create 300 83948 mom yes rot no dist gaussian
fix             1 all npt temp 300 300 0.2 iso 0 0 2.0

thermo          5000
run             5000

unfix           1
reset_timestep 0
timestep        0.005
fix             myhug all nphug temp 300 300 0.2 z 200000 200000 2.0 drag 1.0 scalexz no scaleyz no

variable        dele equal f_myhug[1]
variable        us equal f_myhug[2]
variable        up equal f_myhug[3]
variable        pzz equal pzz
variable        tau equal 0.5*(pzz-0.5*(pxx+pyy))
variable        time equal dt*step

group           gCa type 1
group           gAl type 2
group           gSi type 3
group           gO  type 4

compute         msdAll all msd com yes
compute         msdCa  gCa msd com yes
compute         msdAl  gAl msd com yes
compute         msdSi  gSi msd com yes
compute         msdO   gO  msd com yes

variable        Dall_2pt equal c_msdAll[4]/6/(step*dt+1.0e-6)

fix             outCa gCa ave/time 100 10 1000 c_msdCa[4] file msd-Ca-20GPa-Du-30k.dat
fix             outAl gAl ave/time 100 10 1000 c_msdAl[4] file msd-Al-20GPa-Du-30k.dat
fix             outSi gSi ave/time 100 10 1000 c_msdSi[4] file msd-Si-20GPa-Du-30k.dat
fix             outO  gO  ave/time 100 10 1000 c_msdO[4] file msd-O-20GPa-Du-30k.dat

thermo          1000
thermo_style    custom step temp pzz v_us v_up v_tau lz lx ly xy xz yz vol c_msdAll[4] v_Dall_2pt press pxx pyy pxy pxz pyz density pe

dump            1 all xyz 10000 anorthite-shock-20GPa-Du-30k.xyz
run             30000
print "UNIAX_DONE D_Du_anorthite_20"
