# D1-D2 Baseline Diagnostic Report (mace_mp0_small)

## 1. D1 Single-Point Slice Summary

| slice      |   n_configs |   e_mae_meV_atom |   e_rmse_meV_atom |   f_mae_all_eV_A |   f_rmse_all_eV_A |   f_cos_all |   f_mae_host_eV_A |   f_mae_guest_eV_A |   f_cos_guest |   mean_wall_time_s |
|:-----------|------------:|-----------------:|------------------:|-----------------:|------------------:|------------:|------------------:|-------------------:|--------------:|-------------------:|
| Category_A |           8 |          89.4185 |          110.447  |         0.178573 |          0.249229 |   0.0535111 |          0.178428 |          0.158364  |      0.156005 |           0.620563 |
| Category_C |          10 |          68.7295 |           91.5494 |         0.1613   |          0.22428  |   0.0463539 |          0.162361 |          0.0709109 |      0.266719 |           0.64133  |
| Category_D |           6 |          14.9988 |           32.9052 |         0.124616 |          0.176899 |   0.0285074 |          0.125331 |          0.076127  |      0.234394 |           0.580267 |
| OVERALL    |          24 |          62.1931 |           88.4822 |         0.157887 |          0.220751 |   0.044278  |          0.158459 |          0.0961844 |      0.227708 |           0.619142 |

## 2. D2 Relaxation Convergence & Geometry Summary

| config_id                             | system_id                       | category   | sub_type            | status            |   steps |   fmax_final_eV_A |   delta_e_relax_eV |   rmsd_all_A |   rmsd_guest_A |   guest_rot_deg |   d_hg_init_A |   d_hg_final_A |   min_dist_final_A |   wall_time_s |   error |
|:--------------------------------------|:--------------------------------|:-----------|:--------------------|:------------------|--------:|------------------:|-------------------:|-------------:|---------------:|----------------:|--------------:|---------------:|-------------------:|--------------:|--------:|
| A_003_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | A          | low_energy_bound    | converged         |      89 |           0.04674 |           -4.14547 |       0.3107 |         0.6621 |            9.98 |         2.043 |          2.032 |              0.973 |         39.1  |     nan |
| A_004_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | A          | low_energy_bound    | converged         |      51 |           0.04851 |           -0.44953 |       0.1639 |         0.5053 |           21.58 |         2.676 |          2.399 |              1.018 |         16.25 |     nan |
| B_009_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | B          | rot_30deg           | converged         |      92 |           0.04716 |           -4.22889 |       0.3189 |         0.6878 |           27.8  |         2.263 |          2.055 |              0.973 |         39.84 |     nan |
| B_010_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_180deg          | converged         |      90 |           0.04417 |           -0.75146 |       0.2888 |         1.1402 |           65.6  |         2.839 |          2.409 |              1.019 |         28.41 |     nan |
| B_011_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_90deg           | converged         |      54 |           0.04572 |           -0.56316 |       0.1861 |         0.7182 |          143.12 |         3.082 |          2.392 |              1.018 |         17.26 |     nan |
| B_012_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | trans_+0.60A        | converged         |      56 |           0.04858 |           -0.51431 |       0.1938 |         0.7526 |           21.04 |         3.118 |          2.411 |              1.018 |         17.83 |     nan |
| C_021_COKNAT_0.11_0_mmen_20           | COKNAT_0.11_0_mmen_20           | C          | close_contact_polar | max_steps_reached |     100 |           0.2635  |           -2.57369 |       0.3544 |         0.8113 |           30.77 |         1.548 |          1.366 |              0.968 |         49.98 |     nan |
| C_022_ja300034j_si_002_0.16_0_mmen_18 | ja300034j_si_002_0.16_0_mmen_18 | C          | close_contact_polar | converged         |      71 |           0.03558 |           -0.88167 |       0.1599 |         0.6037 |          111.38 |         1.866 |          1.716 |              0.968 |         29.52 |     nan |
| C_023_CAXVOO_0.08_0_een_33            | CAXVOO_0.08_0_een_33            | C          | close_contact_polar | max_steps_reached |     100 |           0.10603 |           -5.02862 |       0.3768 |         0.9078 |           57.65 |         1.907 |          1.853 |              0.97  |         79.2  |     nan |

## 3. Top Outlier Configurations

| config_id                    | category   | sub_type            |   f_rmse_all_eV_A |   f_mae_guest_eV_A |   rmsd_guest_A | status            |
|:-----------------------------|:-----------|:--------------------|------------------:|-------------------:|---------------:|:------------------|
| C_023_CAXVOO_0.08_0_een_33   | C          | close_contact_polar |          0.265785 |          0.0581149 |         0.9078 | max_steps_reached |
| C_021_COKNAT_0.11_0_mmen_20  | C          | close_contact_polar |          0.182973 |          0.120416  |         0.8113 | max_steps_reached |
| A_003_AQUCOG_0.11_0_dmen_5.5 | A          | low_energy_bound    |          0.426754 |          0.0493006 |         0.6621 | converged         |
| C_029_AQUCOG_0.11_0_dmen_5.5 | C          | close_contact_polar |          0.438071 |          0.0513273 |       nan      | nan               |
| A_005_CAXVOO_0.08_0_mmen_14  | A          | low_energy_bound    |          0.301306 |          0.0825963 |       nan      | nan               |

Figures saved under `results/figures/mace_mp0_small/`.
