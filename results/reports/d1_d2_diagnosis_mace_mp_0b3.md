# D1-D2 Baseline Diagnostic Report (mace_mp_0b3)

## 1. D1 Single-Point Slice Summary

| slice      |   n_configs |   e_mae_meV_atom |   e_rmse_meV_atom |   f_mae_all_eV_A |   f_rmse_all_eV_A |   f_cos_all |   f_mae_host_eV_A |   f_mae_guest_eV_A |   f_cos_guest |   mean_wall_time_s |
|:-----------|------------:|-----------------:|------------------:|-----------------:|------------------:|------------:|------------------:|-------------------:|--------------:|-------------------:|
| Category_A |           8 |         112.041  |          134.861  |        0.137631  |          0.206722 |   0.0404058 |         0.138048  |          0.0783574 |      0.2984   |            1.22843 |
| Category_C |          10 |          81.8038 |          107.549  |        0.133062  |          0.197851 |   0.0798461 |         0.133856  |          0.062828  |      0.547742 |            1.31755 |
| Category_D |           6 |          40.4701 |           52.3304 |        0.0932955 |          0.129868 |   0.0274651 |         0.0937733 |          0.0604799 |      0.280077 |            1.27598 |
| OVERALL    |          24 |          81.5496 |          107.548  |        0.124643  |          0.183812 |   0.0536041 |         0.125233  |          0.0664229 |      0.40674  |            1.27745 |

## 2. D2 Relaxation Convergence & Geometry Summary

| config_id                             | system_id                       | category   | sub_type            | status            |   steps |   fmax_final_eV_A |   delta_e_relax_eV |   rmsd_all_A |   rmsd_guest_A |   guest_rot_deg |   d_hg_init_A |   d_hg_final_A |   min_dist_final_A |   wall_time_s |   error |
|:--------------------------------------|:--------------------------------|:-----------|:--------------------|:------------------|--------:|------------------:|-------------------:|-------------:|---------------:|----------------:|--------------:|---------------:|-------------------:|--------------:|--------:|
| A_003_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | A          | low_energy_bound    | max_steps_reached |     100 |           0.16589 |           -4.11966 |       0.5436 |         0.8887 |           33.69 |         2.043 |          2.184 |              0.972 |        105.79 |     nan |
| A_004_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | A          | low_energy_bound    | converged         |      54 |           0.04706 |           -0.31014 |       0.1647 |         0.278  |           12.99 |         2.676 |          2.326 |              1.019 |         41.32 |     nan |
| B_009_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | B          | rot_30deg           | max_steps_reached |     100 |           0.17785 |           -4.19028 |       0.5485 |         1.0975 |           61.53 |         2.263 |          2.241 |              0.972 |        104.35 |     nan |
| B_010_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_180deg          | converged         |      57 |           0.04839 |           -0.55633 |       0.2089 |         0.9086 |           55.33 |         2.839 |          2.322 |              1.019 |         37.21 |     nan |
| B_011_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_90deg           | converged         |      46 |           0.04963 |           -0.42912 |       0.1597 |         0.6154 |          144.74 |         3.082 |          2.334 |              1.019 |         29.38 |     nan |
| B_012_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | trans_+0.60A        | converged         |      45 |           0.04544 |           -0.4418  |       0.1702 |         0.7018 |           15.82 |         3.118 |          2.333 |              1.018 |         30.14 |     nan |
| C_021_COKNAT_0.11_0_mmen_20           | COKNAT_0.11_0_mmen_20           | C          | close_contact_polar | max_steps_reached |     100 |           0.0867  |           -2.05697 |       0.3013 |         0.796  |           34.58 |         1.548 |          1.138 |              0.975 |        124.75 |     nan |
| C_022_ja300034j_si_002_0.16_0_mmen_18 | ja300034j_si_002_0.16_0_mmen_18 | C          | close_contact_polar | converged         |      59 |           0.04321 |           -0.70813 |       0.1721 |         0.7024 |           68.62 |         1.866 |          1.795 |              0.971 |         61.61 |     nan |
| C_023_CAXVOO_0.08_0_een_33            | CAXVOO_0.08_0_een_33            | C          | close_contact_polar | max_steps_reached |     100 |           0.20372 |           -3.61557 |       0.383  |         0.5762 |           44.67 |         1.907 |          1.872 |              0.968 |        212.74 |     nan |

## 3. Top Outlier Configurations

| config_id                    | category   | sub_type            |   f_rmse_all_eV_A |   f_mae_guest_eV_A |   rmsd_guest_A | status            |
|:-----------------------------|:-----------|:--------------------|------------------:|-------------------:|---------------:|:------------------|
| A_003_AQUCOG_0.11_0_dmen_5.5 | A          | low_energy_bound    |          0.364765 |          0.0276149 |         0.8887 | max_steps_reached |
| C_023_CAXVOO_0.08_0_een_33   | C          | close_contact_polar |          0.216958 |          0.0572419 |         0.5762 | max_steps_reached |
| C_021_COKNAT_0.11_0_mmen_20  | C          | close_contact_polar |          0.127648 |          0.177269  |         0.796  | max_steps_reached |
| B_009_AQUCOG_0.11_0_dmen_5.5 | B          | rot_30deg           |        nan        |        nan         |         1.0975 | max_steps_reached |
| C_029_AQUCOG_0.11_0_dmen_5.5 | C          | close_contact_polar |          0.371294 |          0.0383429 |       nan      | nan               |

Figures saved under `results/figures/mace_mp_0b3/`.
