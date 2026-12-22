IPS THESIS CODE - sorted by thesis section
Section, figure and table numbers are those of the thesis (December 2026).

Folder / file                                What it gives in the thesis
---------------------------------------------------------------------------------------------
ch2_theory
  sec2_2_1_speed_of_sound_fig.m              Fig. 2.1 (speed of sound; ranging error from temperature)
  sec2_2_2_air_absorption_calc.m             air absorption at 40 kHz in 2.2.2 (ISO 9613-1; 1.32 dB/m
                                             at 20 degC, 50 % RH)
  sec2_3_4_multilateration_fig.m             Fig. 2.2 (multilateration with three beacons)

ch4_1_measurement                            4.1.4: system check, signal check, grid capture script

ch4_2_to_4_8_results
  sec4_2_to_4_8_make_results.m               all chapter 4 results of S3, S4, S6 and S7
      fig01 -> Fig. 4.3 and Table 4.8        fig06 -> Fig. 4.8 and Table 4.17
      fig11 -> Fig. 4.4 and Table 4.10       fig12 -> Fig. 4.10 and Table 4.18
      fig03 -> Fig. 4.5 and Table 4.13       fig08 -> Fig. 4.11 and Table 4.19
      fig05 -> Fig. 4.6 and Table 4.14       fig09 -> Fig. 4.13 and Table 4.20
      fig04 -> Fig. 4.7 and Table 4.15
      fig02, fig07, fig10: extra figures (Appendix 7)
      Writes the figures, all_tables.xlsx, results_log.txt and results.mat into ips_data\results_ch4
  sec4_6_2_correlation_figs.m                Fig. 4.9 (cross-correlation, M5 against M6) and
                                             Appendix P7.1, P7.2
  sec4_6_noise_example.m                     Section 4.6.3: one real burst (S4, A, centre, B1) with
                                             added noise 0 / 20 / 80 counts, M4 and M6 arrivals

ch4_9_room
  sec4_9_room_analysis.m                     room session S9: Tables 4.22 and 4.23
  sec4_9_room_geometry_check.m               room session S9: measured against true distances and
                                             nominal / tape / self-calibrated beacon positions (4.9.4)
  sec4_9_room_figures.m                      room session S9: figures of 4.9 (room map, M1 against M6,
                                             ranging error A against D, repeatability against accuracy)

appendix7_extra
  app7_trilateration_figs.m                  Appendix P7.3 (distance circles at grid points)

common
  save_big.m                                 save_big(gcf, 'name.png'): figure 17 cm wide, 600 dpi

The simulation (Sections 3.6 and 4.11) is in ..\..\Simulink_results.

HOW TO RUN (MATLAB R2025b, base MATLAB)
1. Keep the folders as they are in the repository: the scripts find the data in ..\..\ips_data by
   themselves. To use another place, change the path line at the top of each chapter 4 script.
2. Run sec4_2_to_4_8_make_results first, then the other scripts in any order.
3. The chapter 2 scripts need no data; they save into a folder thesis_figures next to the script.
