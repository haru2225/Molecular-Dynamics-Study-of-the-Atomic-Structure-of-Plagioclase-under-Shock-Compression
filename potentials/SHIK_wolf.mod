# SHIK with pair_style shik/wolf, identical to the albite and anorthite runs
# (A/albite/in.A and A/anorthite/in.A; Ca set of the anorthite runs).
# Atom types: 1 = Si, 2 = O, 3 = Al, 4 = Na, 5 = Ca. Charges come from the data file
# (Si 1.7755, Al 1.6334, Na 0.6018, Ca 1.3967, O neutralizing).
pair_style      shik/wolf 8.0 10.0
pair_coeff      1 1 2798.0  4.4073 0.0    3423204 0.2 0.2  # Si-Si
pair_coeff      1 2 23108   5.0979 139.70 66      0.2 0.2  # Si-O
pair_coeff      1 3 0.0     1.0    0.0    0.0     0.2 0.2  # Si-Al short-range omitted
pair_coeff      1 4 495653  5.4151 0.0    16800   0.2 0.2  # Si-Na
pair_coeff      1 5 544421  5.3256 0.0    16800   0.2 0.2  # Si-Ca
pair_coeff      2 2 1120.5  2.8927 26.132 16800   0.2 0.2  # O-O
pair_coeff      2 3 21740   5.3054 65.815 66      0.2 0.2  # O-Al
pair_coeff      2 4 1127566 6.8986 40.562 16800   0.2 0.2  # O-Na
pair_coeff      2 5 101376  5.2914 68.684 16800   0.2 0.2  # O-Ca
pair_coeff      3 3 1799.1  3.6778 100.0  16800   0.2 0.2  # Al-Al
pair_coeff      3 4 0.0     1.0    0.0    0.0     0.2 0.2  # Al-Na short-range omitted
pair_coeff      3 5 0.0     1.0    0.0    0.0     0.2 0.2  # Al-Ca short-range omitted
pair_coeff      4 4 1476.9  3.4075 0.0    16800   0.2 0.2  # Na-Na
pair_coeff      4 5 0.0     1.0    0.0    0.0     0.2 0.2  # Na-Ca short-range omitted
pair_coeff      5 5 12384   5.4829 0.0    16800   0.2 0.2  # Ca-Ca
neighbor        2.0 bin
neigh_modify    every 1 delay 0 check yes
