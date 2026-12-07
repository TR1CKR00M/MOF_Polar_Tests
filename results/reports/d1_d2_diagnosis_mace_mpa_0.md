# D1-D2 Baseline Diagnostic Report (mace_mpa_0)

## 1. D1 Single-Point Slice Summary

| slice      |   n_configs |   e_mae_meV_atom |   e_rmse_meV_atom |   f_mae_all_eV_A |   f_rmse_all_eV_A |   f_cos_all |   f_mae_host_eV_A |   f_mae_guest_eV_A |   f_cos_guest |   mean_wall_time_s |
|:-----------|------------:|-----------------:|------------------:|-----------------:|------------------:|------------:|------------------:|-------------------:|--------------:|-------------------:|
| Category_A |           8 |         107.338  |          137.38   |        0.144261  |          0.207781 |   0.0402953 |         0.143914  |          0.152847  |      0.2737   |            1.24523 |
| Category_C |          10 |          82.4762 |          116.655  |        0.130743  |          0.188705 |   0.0718168 |         0.131656  |          0.058727  |      0.472072 |            1.38001 |
| Category_D |           6 |          27.8607 |           40.9079 |        0.0942315 |          0.127849 |   0.0815947 |         0.0948659 |          0.0512253 |      0.476197 |            1.32115 |
| OVERALL    |          24 |          77.1096 |          111.264  |        0.126121  |          0.17985  |   0.0637541 |         0.126544  |          0.0823501 |      0.419095 |            1.32037 |

## 2. D2 Relaxation Convergence & Geometry Summary

| config_id                             | system_id                       | category   | sub_type            | status            |   steps |   fmax_final_eV_A |   delta_e_relax_eV |   rmsd_all_A |   rmsd_guest_A |   guest_rot_deg |   d_hg_init_A |   d_hg_final_A |   min_dist_final_A |   wall_time_s |   error |
|:--------------------------------------|:--------------------------------|:-----------|:--------------------|:------------------|--------:|------------------:|-------------------:|-------------:|---------------:|----------------:|--------------:|---------------:|-------------------:|--------------:|--------:|
| A_003_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | A          | low_energy_bound    | max_steps_reached |     100 |           0.1502  |           -4.47712 |       0.4625 |         0.3305 |            2.98 |         2.043 |          2.1   |              0.973 |         83.58 |     nan |
| A_004_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | A          | low_energy_bound    | converged         |      72 |           0.04483 |           -0.52045 |       0.2427 |         0.6071 |           22.91 |         2.676 |          2.329 |              1.022 |         40.03 |     nan |
| B_009_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | B          | rot_30deg           | max_steps_reached |     100 |           0.13294 |           -4.53861 |       0.4569 |         0.4651 |           32.7  |         2.263 |          2.174 |              0.972 |         88.83 |     nan |
| B_010_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_180deg          | converged         |      63 |           0.04678 |           -0.71604 |       0.2525 |         0.9994 |           55.59 |         2.839 |          2.367 |              1.022 |         38.22 |     nan |
| B_011_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_90deg           | converged         |      64 |           0.04817 |           -0.67914 |       0.2354 |         0.8031 |          140.21 |         3.082 |          2.334 |              1.022 |         39.23 |     nan |
| B_012_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | trans_+0.60A        | converged         |      64 |           0.04805 |           -0.63699 |       0.2279 |         0.7074 |           21.93 |         3.118 |          2.337 |              1.022 |         41.14 |     nan |
| C_021_COKNAT_0.11_0_mmen_20           | COKNAT_0.11_0_mmen_20           | C          | close_contact_polar | max_steps_reached |     100 |           0.1078  |           -2.24333 |       0.5086 |         0.9203 |           41.16 |         1.548 |          1.048 |              0.974 |        172.36 |     nan |
| C_022_ja300034j_si_002_0.16_0_mmen_18 | ja300034j_si_002_0.16_0_mmen_18 | C          | close_contact_polar | max_steps_reached |     100 |           0.10884 |           -0.81913 |       0.3973 |         0.9405 |           36.71 |         1.866 |          1.83  |              0.971 |        103.87 |     nan |
| C_023_CAXVOO_0.08_0_een_33            | CAXVOO_0.08_0_een_33            | C          | close_contact_polar | max_steps_reached |     100 |           0.15521 |           -4.56636 |       0.4291 |         0.3434 |           17.27 |         1.907 |          1.896 |              0.97  |        232.12 |     nan |

## 3. Top Outlier Configurations

| config_id                             | category   | sub_type            |   f_rmse_all_eV_A |   f_mae_guest_eV_A |   rmsd_guest_A | status            |
|:--------------------------------------|:-----------|:--------------------|------------------:|-------------------:|---------------:|:------------------|
| A_003_AQUCOG_0.11_0_dmen_5.5          | A          | low_energy_bound    |          0.35546  |          0.0237987 |         0.3305 | max_steps_reached |
| C_022_ja300034j_si_002_0.16_0_mmen_18 | C          | close_contact_polar |          0.134968 |          0.0425872 |         0.9405 | max_steps_reached |
| C_021_COKNAT_0.11_0_mmen_20           | C          | close_contact_polar |          0.12956  |          0.0911442 |         0.9203 | max_steps_reached |
| C_023_CAXVOO_0.08_0_een_33            | C          | close_contact_polar |          0.231371 |          0.0627865 |         0.3434 | max_steps_reached |
| B_009_AQUCOG_0.11_0_dmen_5.5          | B          | rot_30deg           |        nan        |        nan         |         0.4651 | max_steps_reached |

Figures saved under `results/figures/mace_mpa_0/`.
