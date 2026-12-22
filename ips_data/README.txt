IPS THESIS RAW DATA - sorted by thesis section
Keep this folder next to Matlab_codes and Simulink_results (the scripts read it from there).
Section numbers are those of the thesis (December 2026).

FOLDER                                 SESSION  USED IN THE THESIS
sec4_2_S4_grid_ABCD_20261126           S4       1 m x 1 m grid, 25 points, signals A, B, C, D (clean):
                                                4.2, 4.3.1, 4.4, 4.5, 4.6, 4.7, the clean reference
                                                in 4.8 and the grid part of 4.11
sec4_3_S3_grid_A_20261126              S3       1 m x 1 m grid, 25 points, signal A: beacon geometry
                                                (4.3.2, Table 4.13), S3 rows of Table 4.14, repeatability
sec4_8_S6_plastic_20261126             S6       grid with plastic objects, signals A and D (4.8)
sec4_8_S7_boxes_20261126               S7       grid with cardboard boxes, signals A and D (4.8)
sec4_9_S9_room_20261207                S9       real room 2.5 m x 2.5 m, signals A and D (4.9, 4.11);
                                                also raw_centre_172552.mat (room centre test record at 166.7 kS/s,
                                                not used for the results) and the
                                                room outputs (room_results.csv, room_*.png)
results_ch4                                     output of sec4_2_to_4_8_make_results.m: the 12 figures,
                                                all_tables.xlsx, summary.csv, results.mat
                                                (the script writes them again every time it runs)

FILE NAMES INSIDE A SESSION FOLDER (not changed: the scripts read these names)
  S4_sigA_x050_y025.mat   session S4, signal A, transmitter at x = 0.50 m, y = 0.25 m
  ..._r2.mat, ..._r3.mat  repeat at the same point (used for repeatability)
  S4_sigA_calib.mat       calibration at the centre, 50 bursts (S4 used calib_r3)
  setup.mat               beacon positions, bursts, signals and firmware of the session
  log.csv                 one line per file (time, signal, position, temperature, note);
                          it still shows the original folder names of the measurement day
  live_results.mat        live estimates during the measurement (not the final numbers)
Each point file holds raw = 4000 samples x 20 bursts x 4 beacons (12-bit ADC counts),
fs = 500 kS/s, signal, tag position, temperature, time, beacon positions, note, firmware.

FILES LEFT OUT OF THE RESULTS (they stay in the folders)
  S6_sigA_x100_y050.mat, S6_sigD_x100_y050.mat     transmitter was really at (0.75, 0.50)
  S7_sigA_x050_y050_r2.mat, S7_sigD_x050_y050_r2.mat  transmitter was really at (0.00, 0.50)
  S9: excluded captures are listed with their reason in room_results.csv

NOT USED IN THE THESIS (not_used_in_thesis)
  S0_bringup_24nov                      first tests (noise, symmetry, threshold vs envelope), cal_try.mat
  S1_debug_20261125, S2_debug_20261125, S2_debug_20261126   setup and debugging sessions
  S5_objects_calibration_only_20261126  calibration with objects, no grid points
  S3_old_live_figures                   live plots of S3 and reprocess_S3.mat (old analysis)
  results_simple_figures_not_used       older simple figures (not in the thesis)
