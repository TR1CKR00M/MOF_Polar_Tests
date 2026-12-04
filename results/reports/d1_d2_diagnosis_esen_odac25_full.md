# D1-D2 Baseline Diagnostic Report (esen_odac25_full)

## 1. D1 Single-Point Slice Summary

| slice      |   n_configs |   e_mae_meV_atom |   e_rmse_meV_atom |   f_mae_all_eV_A |   f_rmse_all_eV_A |   f_cos_all |   f_mae_host_eV_A |   f_mae_guest_eV_A |   f_cos_guest |   mean_wall_time_s |
|:-----------|------------:|-----------------:|------------------:|-----------------:|------------------:|------------:|------------------:|-------------------:|--------------:|-------------------:|
| Category_A |           8 |         0.211216 |          0.281218 |       0.00298273 |        0.00455482 |    0.797014 |        0.00298467 |         0.00264291 |      0.98373  |            13.6921 |
| Category_C |          10 |         0.248239 |          0.357333 |       0.00382342 |        0.00652603 |    0.778664 |        0.00381893 |         0.00420333 |      0.904932 |            15.8798 |
| Category_D |           6 |         0.319696 |          0.402769 |       0.00288567 |        0.00615815 |    0.742731 |        0.00289286 |         0.00234226 |      0.980769 |            14.8581 |
| OVERALL    |          24 |         0.253762 |          0.346583 |       0.00330875 |        0.00577699 |    0.775797 |        0.00330932 |         0.0032702  |      0.947105 |            14.8951 |

## 2. D2 Relaxation Convergence & Geometry Summary

| config_id                             | system_id                       | category   | sub_type            | status    |   steps |   fmax_final_eV_A |   delta_e_relax_eV |   rmsd_all_A |   rmsd_guest_A |   guest_rot_deg |   d_hg_init_A |   d_hg_final_A |   min_dist_final_A |   wall_time_s |   error |
|:--------------------------------------|:--------------------------------|:-----------|:--------------------|:----------|--------:|------------------:|-------------------:|-------------:|---------------:|----------------:|--------------:|---------------:|-------------------:|--------------:|--------:|
| A_003_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | A          | low_energy_bound    | converged |       1 |           0.02929 |           -0.0006  |       0.0003 |         0.0004 |            0.05 |         2.043 |          2.043 |              0.972 |          9.85 |     nan |
| C_021_COKNAT_0.11_0_mmen_20           | COKNAT_0.11_0_mmen_20           | C          | close_contact_polar | converged |       0 |           0.04392 |            0       |       0      |         0      |            0    |         1.548 |          1.548 |              0.971 |          0    |     nan |
| C_023_CAXVOO_0.08_0_een_33            | CAXVOO_0.08_0_een_33            | C          | close_contact_polar | converged |      11 |           0.04897 |           -0.0242  |       0.0107 |         0.0423 |            6.01 |         1.907 |          1.918 |              0.972 |        582.35 |     nan |
| A_004_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | A          | low_energy_bound    | converged |       0 |           0.03397 |            0       |       0      |         0      |            0    |         2.676 |          2.676 |              1.023 |          0    |     nan |
| B_009_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | B          | rot_30deg           | converged |      30 |           0.03659 |           -0.08672 |       0.0511 |         0.3634 |           29.55 |         2.263 |          2.075 |              0.972 |        363.41 |     nan |
| B_010_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_180deg          | converged |      45 |           0.04281 |           -0.20018 |       0.118  |         0.6895 |           41.95 |         2.839 |          2.626 |              1.024 |        196.26 |     nan |
| B_011_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_90deg           | converged |      26 |           0.04168 |           -0.09595 |       0.0751 |         0.4309 |          155.21 |         3.082 |          2.695 |              1.024 |        114.54 |     nan |
| B_012_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | trans_+0.60A        | converged |      39 |           0.04867 |           -0.08853 |       0.1068 |         0.5951 |           12.37 |         3.118 |          2.62  |              1.023 |        192.57 |     nan |
| C_022_ja300034j_si_002_0.16_0_mmen_18 | ja300034j_si_002_0.16_0_mmen_18 | C          | close_contact_polar | converged |       1 |           0.0487  |           -0.00043 |       0.0002 |         0.0005 |            0.04 |         1.866 |          1.866 |              0.972 |         10.73 |     nan |

## 3. Top Outlier Configurations

| config_id                      | category   | sub_type     |   f_rmse_all_eV_A |   f_mae_guest_eV_A |   rmsd_guest_A | status    |
|:-------------------------------|:-----------|:-------------|------------------:|-------------------:|---------------:|:----------|
| B_010_ja300034j_si_002_eeen_16 | B          | rot_180deg   |       nan         |       nan          |         0.6895 | converged |
| B_012_ja300034j_si_002_eeen_16 | B          | trans_+0.60A |       nan         |       nan          |         0.5951 | converged |
| B_011_ja300034j_si_002_eeen_16 | B          | rot_90deg    |       nan         |       nan          |         0.4309 | converged |
| B_009_AQUCOG_0.11_0_dmen_5.5   | B          | rot_30deg    |       nan         |       nan          |         0.3634 | converged |
| D_032_PAJSAX_0.02_0_ipen_100   | D          | multi_guest  |         0.0232424 |         0.00254313 |       nan      | nan       |

Figures saved under `results/figures/esen_odac25_full/`.
