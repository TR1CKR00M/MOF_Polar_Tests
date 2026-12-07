# D1-D2 Baseline Diagnostic Report (mace_omat_0)

## 1. D1 Single-Point Slice Summary

| slice      |   n_configs |   e_mae_meV_atom |   e_rmse_meV_atom |   f_mae_all_eV_A |   f_rmse_all_eV_A |   f_cos_all |   f_mae_host_eV_A |   f_mae_guest_eV_A |   f_cos_guest |   mean_wall_time_s |
|:-----------|------------:|-----------------:|------------------:|-----------------:|------------------:|------------:|------------------:|-------------------:|--------------:|-------------------:|
| Category_A |           8 |          177.235 |           197.512 |         0.220337 |          0.311376 |   0.0334839 |          0.221145 |          0.164494  |      0.222008 |            1.2943  |
| Category_C |          10 |          147.747 |           170.891 |         0.191882 |          0.272492 |   0.0366046 |          0.19356  |          0.0594122 |      0.345454 |            1.47791 |
| Category_D |           6 |          109.868 |           110.692 |         0.142067 |          0.189456 |   0.0519316 |          0.143055 |          0.0751563 |      0.245465 |            1.34472 |
| OVERALL    |          24 |          148.106 |           168.033 |         0.188913 |          0.264694 |   0.0393961 |          0.190129 |          0.0923648 |      0.284517 |            1.38341 |

## 2. D2 Relaxation Convergence & Geometry Summary

| config_id                             | system_id                       | category   | sub_type            | status            |   steps |   fmax_final_eV_A |   delta_e_relax_eV |   rmsd_all_A |   rmsd_guest_A |   guest_rot_deg |   d_hg_init_A |   d_hg_final_A |   min_dist_final_A |   wall_time_s |   error |
|:--------------------------------------|:--------------------------------|:-----------|:--------------------|:------------------|--------:|------------------:|-------------------:|-------------:|---------------:|----------------:|--------------:|---------------:|-------------------:|--------------:|--------:|
| A_003_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | A          | low_energy_bound    | converged         |      84 |           0.04611 |           -3.97645 |       0.2791 |         0.5566 |            5.78 |         2.043 |          2.036 |              0.975 |         90.78 |     nan |
| A_004_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | A          | low_energy_bound    | converged         |      71 |           0.04124 |           -1.1582  |       0.3034 |         0.373  |            9.58 |         2.676 |          2.542 |              1.02  |         54.45 |     nan |
| B_009_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | B          | rot_30deg           | converged         |      89 |           0.04953 |           -4.0533  |       0.289  |         0.5922 |           34.92 |         2.263 |          2.057 |              0.975 |         99.5  |     nan |
| B_010_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_180deg          | converged         |      68 |           0.04875 |           -1.39105 |       0.3063 |         0.7864 |           46.34 |         2.839 |          2.557 |              1.02  |         45.74 |     nan |
| B_011_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_90deg           | converged         |      66 |           0.04981 |           -1.27195 |       0.298  |         0.6075 |          150.65 |         3.082 |          2.543 |              1.02  |         41.41 |     nan |
| B_012_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | trans_+0.60A        | converged         |      63 |           0.04719 |           -1.19492 |       0.2939 |         0.5478 |            9.67 |         3.118 |          2.569 |              1.02  |         40.31 |     nan |
| C_021_COKNAT_0.11_0_mmen_20           | COKNAT_0.11_0_mmen_20           | C          | close_contact_polar | max_steps_reached |     100 |           0.06807 |           -3.15077 |       0.3926 |         0.8127 |           34.75 |         1.548 |          1.087 |              0.973 |        118.05 |     nan |
| C_022_ja300034j_si_002_0.16_0_mmen_18 | ja300034j_si_002_0.16_0_mmen_18 | C          | close_contact_polar | max_steps_reached |     100 |           0.07593 |           -2.28945 |       0.3937 |         0.5959 |           53.71 |         1.866 |          1.735 |              0.968 |         97.09 |     nan |
| C_023_CAXVOO_0.08_0_een_33            | CAXVOO_0.08_0_een_33            | C          | close_contact_polar | max_steps_reached |     100 |           0.11616 |           -6.81812 |       0.3842 |         1.1278 |           71.75 |         1.907 |          2.165 |              0.969 |        195.21 |     nan |

## 3. Top Outlier Configurations

| config_id                             | category   | sub_type            |   f_rmse_all_eV_A |   f_mae_guest_eV_A |   rmsd_guest_A | status            |
|:--------------------------------------|:-----------|:--------------------|------------------:|-------------------:|---------------:|:------------------|
| C_023_CAXVOO_0.08_0_een_33            | C          | close_contact_polar |          0.366677 |          0.0908052 |         1.1278 | max_steps_reached |
| C_021_COKNAT_0.11_0_mmen_20           | C          | close_contact_polar |          0.291353 |          0.104837  |         0.8127 | max_steps_reached |
| C_022_ja300034j_si_002_0.16_0_mmen_18 | C          | close_contact_polar |          0.231484 |          0.0423147 |         0.5959 | max_steps_reached |
| A_003_AQUCOG_0.11_0_dmen_5.5          | A          | low_energy_bound    |          0.444204 |          0.0623221 |         0.5566 | converged         |
| C_029_AQUCOG_0.11_0_dmen_5.5          | C          | close_contact_polar |          0.451282 |          0.0316302 |       nan      | nan               |

Figures saved under `results/figures/mace_omat_0/`.
