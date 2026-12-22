ULTRASONIC IPS SIMULATION (Simulink + MATLAB)
Requires MATLAB + Simulink (R2025b). No other toolboxes.
Keep all .m files and the .slx in this folder and make it the MATLAB current folder.

WHAT IS IN THE THESIS AND WHICH FILE MAKES IT
  Section 3.6.1, Fig. 3.9 a) and b) (Simulink model and beacon subsystem)
      build_ips_model          builds ips_ultrasound_model.slx and saves the two pictures
      export_model_figures     (called by build_ips_model) -> exported_figures\fig_3_10a_model.png,
                               fig_3_10b_beacon.png (also .svg and .emf)
  Section 3.6.2, accuracy expected before the measurements (1 x 1 m grid, signals A and D)
      sim_predicted_accuracy   error budget (noise, temperature, beacon x-y, beacon height, placement),
                               error of every grid point, noise test and obstacle test (wall,
                               blocked beacon) -> results_sim_vs_real\fig_sim_budget.png,
                               fig_sim_error_map.png, fig_sim_noise_test.png, fig_sim_obstacles.png,
                               sim_predicted_accuracy.csv
  Section 3.6.2 (Fig. 3.10) and Section 4.11 (simulation against measurement, Fig. 4.15)
      sim_vs_real              matched to the hardware: 500 kS/s, 4000 samples, noise 2.3 counts (lab)
                               and 3.5 counts (room), signal A amplitude 121 counts, -10 dB width
                               1.46 kHz, fitted lab beacons (Table 4.13) and room beacons; method M6.
                               Writes the folder results_sim_vs_real (figures, sim_vs_real.csv).
      sim_room_compare         model against the measurements (Section 4.11) -> fig_compare_offsets.png
                               (calibration offset of each beacon: model, lab S4, room S9),
                               fig_compare_grid.png (1 x 1 m grid, error of every point: model and S4),
                               fig_compare_room.png (room, error of every point: model and S9). Reads ..\ips_data (S9, S4 calibration,
                               results_ch4\all_points.csv from make_results.m).
      sim_error_budget         error budget for the 1 x 1 m grid: ADC noise, temperature, placement,
                               beacon height and the measured ranging error added to the model ->
                               results_sim_vs_real\fig_sim_error_budget.png, error_budget.csv
  Appendix 5
      check_sim_vs_slx         shows that sim_vs_real uses the same signals as the Simulink model

MODEL FILES (needed by the scripts above)
  ips_ultrasound_model.slx   the Simulink model
  ips_default_params.m       all parameters
  ips_filters.m              transducer resonance and beacon amplifier as discrete filters
  ips_make_waveform.m        transmit signals A-D
  ips_scene.m                path delays and gains for one tag position
  ips_assign.m               passes the variables to the model
  ips_run_once.m             one simulated measurement (4 ADC records)
  ips_run_fast.m             the same model as vector code (used only if ENGINE = 'matlab')

HOW TO RUN
  1. cd into this folder in MATLAB.
  2. build_ips_model     -> model and the Fig. 3.9 pictures
  3. sim_vs_real         -> results of 3.6.2 and 4.11 (first run 2-4 min, later about 1 min)
  4. sim_predicted_accuracy -> results of 3.6.2 (first run also runs the model for the wall and
                              blocked-beacon cases, a few minutes; later runs load them)
  5. sim_error_budget    -> error budget figure for 4.11 (uses the model records saved by step 3)
  6. sim_room_compare    -> room comparison figures for 4.11 (uses the model records saved by step 3)
