# D1-D2 Baseline Diagnostic Report (mace_polar_1m)

## 1. D1 Single-Point Slice Summary

| slice      |   n_configs |   e_mae_meV_atom |   e_rmse_meV_atom |   f_mae_all_eV_A |   f_rmse_all_eV_A |   f_cos_all |   f_mae_host_eV_A |   f_mae_guest_eV_A |   f_cos_guest |   mean_wall_time_s |
|:-----------|------------:|-----------------:|------------------:|-----------------:|------------------:|------------:|------------------:|-------------------:|--------------:|-------------------:|
| Category_A |           8 |      3.5407e+06  |       3.71268e+06 |         0.508665 |          0.749271 |   0.0369913 |          0.507113 |           0.597547 |    -0.193334  |            6.45075 |
| Category_C |          10 |      3.66509e+06 |       3.81369e+06 |         0.365748 |          0.536696 |   0.016066  |          0.366678 |           0.273416 |     0.365179  |            7.39346 |
| Category_D |           6 |      1.91921e+06 |       2.08179e+06 |         0.245045 |          0.335638 |   0.0417178 |          0.244508 |           0.282865 |    -0.0579188 |            8.89782 |
| OVERALL    |          24 |      3.18716e+06 |       3.42611e+06 |         0.383212 |          0.55729  |   0.029454  |          0.382947 |           0.364392 |     0.0974672 |            7.45531 |

## 2. D2 Relaxation Convergence & Geometry Summary

| config_id                             | system_id                       | category   | sub_type            | status            |   steps |   fmax_final_eV_A |   delta_e_relax_eV |   rmsd_all_A |   rmsd_guest_A |   guest_rot_deg |   d_hg_init_A |   d_hg_final_A |   min_dist_final_A |   wall_time_s |   error |
|:--------------------------------------|:--------------------------------|:-----------|:--------------------|:------------------|--------:|------------------:|-------------------:|-------------:|---------------:|----------------:|--------------:|---------------:|-------------------:|--------------:|--------:|
| A_003_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | A          | low_energy_bound    | converged         |      90 |           0.04586 |           -5.5     |       0.2961 |         0.8532 |           15.3  |         2.043 |          2.113 |              0.964 |        431.67 |     nan |
| A_004_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | A          | low_energy_bound    | converged         |      63 |           0.04914 |           -0.46875 |       0.1709 |         0.4457 |           11.74 |         2.676 |          2.405 |              1.017 |        177.95 |     nan |
| B_009_AQUCOG_0.11_0_dmen_5.5          | AQUCOG_0.11_0_dmen_5.5          | B          | rot_30deg           | max_steps_reached |     100 |           0.05972 |           -5.625   |       0.327  |         1.0245 |           46.16 |         2.263 |          2.113 |              0.964 |        502.11 |     nan |
| B_010_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_180deg          | converged         |      71 |           0.04737 |           -0.71875 |       0.1971 |         0.8128 |           43.98 |         2.839 |          2.398 |              1.017 |        227.65 |     nan |
| B_011_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | rot_90deg           | converged         |      53 |           0.04002 |           -0.59375 |       0.1575 |         0.5757 |          154.54 |         3.082 |          2.415 |              1.017 |        171.75 |     nan |
| B_012_ja300034j_si_002_eeen_16        | ja300034j_si_002_eeen_16        | B          | trans_+0.60A        | converged         |      58 |           0.04522 |           -0.59375 |       0.193  |         0.857  |           14.09 |         3.118 |          2.418 |              1.017 |        178.16 |     nan |
| C_021_COKNAT_0.11_0_mmen_20           | COKNAT_0.11_0_mmen_20           | C          | close_contact_polar | max_steps_reached |     100 |           0.07903 |           -3.25    |       0.2765 |         0.6378 |           38.02 |         1.548 |          1.071 |              0.962 |        648.14 |     nan |
| C_022_ja300034j_si_002_0.16_0_mmen_18 | ja300034j_si_002_0.16_0_mmen_18 | C          | close_contact_polar | converged         |      69 |           0.04843 |           -1.0625  |       0.1751 |         0.1786 |            9.32 |         1.866 |          1.98  |              0.96  |        386.77 |     nan |
| C_023_CAXVOO_0.08_0_een_33            | CAXVOO_0.08_0_een_33            | C          | close_contact_polar | max_steps_reached |     100 |           0.09165 |          -17       |       0.4355 |         0.4555 |           42.76 |         1.907 |          2.021 |              0.963 |       1225.04 |     nan |

## 3. Top Outlier Configurations

| config_id                    | category   | sub_type            |   f_rmse_all_eV_A |   f_mae_guest_eV_A |   rmsd_guest_A | status            |
|:-----------------------------|:-----------|:--------------------|------------------:|-------------------:|---------------:|:------------------|
| C_023_CAXVOO_0.08_0_een_33   | C          | close_contact_polar |          0.839008 |           0.336953 |         0.4555 | max_steps_reached |
| C_021_COKNAT_0.11_0_mmen_20  | C          | close_contact_polar |          0.326155 |           0.272945 |         0.6378 | max_steps_reached |
| A_008_CAXWEF_0.08_0_mmen_60  | A          | low_energy_bound    |          1.34493  |           0.606044 |       nan      | nan               |
| B_009_AQUCOG_0.11_0_dmen_5.5 | B          | rot_30deg           |        nan        |         nan        |         1.0245 | max_steps_reached |
| A_007_CAXVOO_0.08_0_eeen_19  | A          | low_energy_bound    |          1.21554  |           0.782482 |       nan      | nan               |

Figures saved under `results/figures/mace_polar_1m/`.
