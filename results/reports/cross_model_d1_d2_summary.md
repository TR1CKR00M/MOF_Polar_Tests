# Cross-Model Unified Comparison (D1-D2)

Energy error definitions:
- `raw_e_mae_meV_atom`: Unaligned total energy difference `(E_pred - E_ref)` (not comparable across DFT/all-electron baselines).
- `aligned_e_mae_meV_atom` (**Scheme B**): Residual after fitting per-element atomic reference offsets.
- `rel_e_mae_meV` (**Scheme A**): Same-`(system_id, n_atoms)` relative energy error across matched configurations.

## 1. Overall Comparison

| run_id           | slice   |   n_configs |   raw_e_mae_meV_atom |   aligned_e_mae_meV_atom |   aligned_e_rmse_meV_atom |   rel_e_mae_meV |   n_rel_pairs |   f_mae_all_eV_A |   f_mae_host_eV_A |   f_mae_guest_eV_A |   f_cos_all |   f_cos_guest |   mean_wall_time_s | d2_convergence   |
|:-----------------|:--------|------------:|---------------------:|-------------------------:|--------------------------:|----------------:|--------------:|-----------------:|------------------:|-------------------:|------------:|--------------:|-------------------:|:-----------------|
| mace_mp0_small   | OVERALL |          24 |         62.1931      |                 1.811    |                  2.95089  |        144.504  |            11 |       0.157887   |        0.158459   |          0.0961844 |    0.044278 |     0.227708  |           0.619142 | 7/9              |
| esen_odac25_full | OVERALL |          24 |          0.253762    |                 0.143422 |                  0.216522 |         63.3542 |            11 |       0.00330875 |        0.00330932 |          0.0032702 |    0.775797 |     0.947105  |          14.8952   | 9/9              |
| mace_polar_1m    | OVERALL |          24 |          3.18716e+06 |                11.2102   |                 17.4083   |        204.461  |            11 |       0.383212   |        0.382947   |          0.364392  |    0.029454 |     0.0974672 |           7.45531  | 6/9              |

## 2. Category Breakdown (A / C / D)

| run_id           | slice      |   n_configs |   raw_e_mae_meV_atom |   aligned_e_mae_meV_atom |   aligned_e_rmse_meV_atom |   rel_e_mae_meV |   n_rel_pairs |   f_mae_all_eV_A |   f_mae_host_eV_A |   f_mae_guest_eV_A |   f_cos_all |   f_cos_guest |   mean_wall_time_s |
|:-----------------|:-----------|------------:|---------------------:|-------------------------:|--------------------------:|----------------:|--------------:|-----------------:|------------------:|-------------------:|------------:|--------------:|-------------------:|
| mace_mp0_small   | Category_A |           8 |         89.4185      |                3.38305   |                 4.57804   |        400.17   |             2 |       0.178573   |        0.178428   |         0.158364   |   0.0535111 |     0.156005  |           0.620563 |
| mace_mp0_small   | Category_C |          10 |         68.7295      |                1.50041   |                 2.01557   |         62.8512 |             5 |       0.1613     |        0.162361   |         0.0709109  |   0.0463539 |     0.266719  |           0.64133  |
| mace_mp0_small   | Category_D |           6 |         14.9988      |                0.232575  |                 0.3401    |        118.738  |             4 |       0.124616   |        0.125331   |         0.076127   |   0.0285074 |     0.234394  |           0.580267 |
| esen_odac25_full | Category_A |           8 |          0.211216    |                0.215346  |                 0.272976  |         38.7377 |             2 |       0.00298273 |        0.00298467 |         0.00264291 |   0.797014  |     0.98373   |          13.6921   |
| esen_odac25_full | Category_C |          10 |          0.248239    |                0.0640766 |                 0.0966996 |         31.7358 |             5 |       0.00382342 |        0.00381893 |         0.00420333 |   0.778664  |     0.904932  |          15.8798   |
| esen_odac25_full | Category_D |           6 |          0.319696    |                0.179766  |                 0.269424  |        115.185  |             4 |       0.00288567 |        0.00289286 |         0.00234226 |   0.742731  |     0.980769  |          14.8581   |
| mace_polar_1m    | Category_A |           8 |          3.5407e+06  |               18.4301    |                23.1553    |        288.714  |             2 |       0.508665   |        0.507113   |         0.597547   |   0.0369913 |    -0.193334  |           6.45075  |
| mace_polar_1m    | Category_C |          10 |          3.66509e+06 |               11.9408    |                17.2679    |        248.268  |             5 |       0.365748   |        0.366678   |         0.273416   |   0.016066  |     0.365179  |           7.39346  |
| mace_polar_1m    | Category_D |           6 |          1.91921e+06 |                0.365982  |                 0.584403  |        107.575  |             4 |       0.245045   |        0.244508   |         0.282865   |   0.0417178 |    -0.0579188 |           8.89782  |

Figures saved under `results/figures/cross_model`.
