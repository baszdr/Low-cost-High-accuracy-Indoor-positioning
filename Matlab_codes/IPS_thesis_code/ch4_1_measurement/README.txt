ch4_1_measurement - Section 4.1.4 (measurement procedure)

  sec4_1_4_system_check.m        system check before each session: 5 bursts per beacon,
                                 noise, peak and arrival time per beacon
  sec4_1_4_check_one_signal.m    record one signal (a-d) on one beacon and plot it
  sec4_1_4_capture_S4_S6_S7.m    capture of a grid session with signals A-D: set sess and sigs at
                                 the top; saves one .mat file per point into
                                 C:\Users\Public\ips_data\<session>_<date>

All three talk to the STM32 over USB (COM port at the top of each script) and need the firmware
in ..\..\..\Firmware_STM32.
