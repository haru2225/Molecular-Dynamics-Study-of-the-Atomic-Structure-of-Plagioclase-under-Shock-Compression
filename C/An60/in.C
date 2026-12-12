# Uniaxial-strain Hugoniostat: fix nphug with 'scalexz no scaleyz no' (the tilts xz and yz stay constant,
# so the cell is compressed along z only). All outputs are written in the job directory.
# SHIK 505 ps Hugoniostat of An60, same protocol as the albite/anorthite series
# (hugoniostat_505ps_SHIK/outputs/hugoniostat-505ps-msd/*/<P>GPa/shock.in:
# from the common ambient state, nphug (300 K, Tdamp 0.2 ps, Pdamp 2 ps, drag 1) along z, 2 fs, 500 ps;
# then 500-505 ps with per-element ordinary MSD (no COM correction, fresh reference at 500 ps) every 0.01 ps -> msd_<tag>.dat.
# Added for An60: snapshots every 50 ps (structures at 0.3/0.5 ns), write_data at 500 and 505 ps.
# usage: lmp -in in.hug2_An60 -var PGPa 35
variable        PGPa     index 35
variable        ambient  index ../../../structures/An60_ambient_SHIK.data
variable        potdir   index ../../../potentials
variable        pot      index SHIK_wolf
variable        tag      index An60-hug2-SHIK-${PGPa}GPa-uniax
variable        Pbar     equal ${PGPa}*10000.0
units           metal
atom_style      charge
boundary        p p p
read_data       ${ambient}
include         ${potdir}/${pot}.mod
timestep        0.002
reset_timestep  0
fix             myhug all nphug temp 300 300 0.2 z ${Pbar} ${Pbar} 2.0 drag 1.0 scalexz no scaleyz no
variable        dele equal f_myhug[1]
variable        us   equal f_myhug[2]
variable        up   equal f_myhug[3]
thermo          50
thermo_style    custom step time temp press pxx pyy pzz pe ke etotal lx ly lz xy xz yz vol density v_dele v_us v_up pxy pxz pyz
thermo_modify   flush yes
dump            snap all custom 25000 ${tag}.lammpstrj id type x y z ix iy iz xu yu zu
dump_modify     snap sort id element Si O Al Na Ca
restart         25000 ${tag}_checkpoint-a.restart ${tag}_checkpoint-b.restart
run             250000
write_data      ${tag}_500ps.data nocoeff
group           msd_Si type 1
compute         m_Si msd_Si msd com no average no
group           msd_O type 2
compute         m_O msd_O msd com no average no
group           msd_Al type 3
compute         m_Al msd_Al msd com no average no
group           msd_Na type 4
compute         m_Na msd_Na msd com no average no
group           msd_Ca type 5
compute         m_Ca msd_Ca msd com no average no
variable        elapsed equal (step-250000)*dt
fix             msdout all ave/time 5 1 5 v_elapsed c_m_Si[1] c_m_Si[2] c_m_Si[3] c_m_Si[4] c_m_O[1] c_m_O[2] c_m_O[3] c_m_O[4] c_m_Al[1] c_m_Al[2] c_m_Al[3] c_m_Al[4] c_m_Na[1] c_m_Na[2] c_m_Na[3] c_m_Na[4] c_m_Ca[1] c_m_Ca[2] c_m_Ca[3] c_m_Ca[4] file msd_${tag}.dat
thermo          5
run             2500
write_data      ${tag}_505ps.data nocoeff
print           "UNIAX_DONE C_An60 ${tag}"
