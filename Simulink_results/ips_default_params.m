function P = ips_default_params()
%IPS_DEFAULT_PARAMS  Parameters of the simulation (hardware of Chapter 3).

%% Time base
P.fsim   = 5e6;          % simulation rate of the "analogue" world, Hz
P.fs_adc = 500e3;        % ADC sampling rate (STM32), S/s  (set per scenario)

%% Signal
P.f0          = 40e3;    % carrier, Hz
P.Ncyc        = 15;      % tone-burst length, cycles (TIM1 RCR = 14)
P.chirp_f1    = 35e3;    % chirp start, Hz
P.chirp_f2    = 45e3;    % chirp stop, Hz
P.chirp_T     = 1e-3;    % chirp duration, s
P.cyc_per_chip = 2;      % carrier cycles per chip for Barker / m-sequence
P.mseq_order  = 5;       % m-sequence length 2^5-1 = 31 chips

%% Transmitter (MA40S4S, Section 3.2)
P.Q_tx  = 10;            % quality factor of transducer resonance [check, BW = f0/Q = 4 kHz]
P.beam6dB = 40;          % beam half-angle at -6 dB (80 deg total), deg
P.P0    = 2.0;           % sound pressure amplitude at 1 m with the 0-6.6 V drive, Pa [check, ~97 dB SPL rms]

%% Propagation
P.T_air     = 22;        % true air temperature, degC
P.T_meas    = 22;        % temperature used by the processing, degC
P.temp_err_std   = 0.5;  % thermometer error, degC (random per measurement)
P.survey_err_std = 0.002;% error of the measured beacon coordinates, m (fixed per setup)
P.alpha_dB  = 1.3;       % air absorption at 40 kHz, dB/m [check ISO 9613-1]

%% Beacon (SPV0142 + TLV365, Section 3.3)
P.S_mic  = 10^((-38+2.5)/20);   % microphone sensitivity at 40 kHz, V/Pa [check]
P.G_amp  = 10;           % |gain| of the inverting stage (R2/R1)
P.fH     = 16e3;         % high-pass corner (R1, C2), Hz
P.fL     = 48e3;         % low-pass corner (R2, C1), Hz
P.Vbias  = 1.65;         % output bias, V
P.Vref   = 3.3;          % ADC reference, V
P.nbits  = 12;           % ADC resolution
P.sigma_out = 5e-3;      % noise std at the ADC input, V [replace with value measured on the breadboard]

%% Geometry (1 x 1 m, beacons at height h above the tag plane)
P.L   = 1.0;                         % side of the test area, m
P.h   = 1.0;                         % beacon height above the tag, m
P.B   = [0 0; 1 0; 0 1; 1 1];        % beacon (x,y), m; row 4 = optional 4th beacon
P.nBeacons = 3;                      % 3 = main tests, 4 = extended tests
P.Bproc = P.B;                       % beacon coordinates used by the processing (B + survey error)

%% Obstacles (off by default)
% Reflector: vertical metal plate, plane x = refl_x (or y = refl_y), affects all beacons
P.refl_on    = false;
P.refl_axis  = 'x';      % 'x' -> plane x = refl_pos ; 'y' -> plane y = refl_pos
P.refl_pos   = 1.15;     % m (15 cm outside the area edge)
P.refl_gamma = 0.9;      % reflection coefficient (metal)
% Blocked line of sight to one beacon (NLOS)
P.block_on      = false;
P.block_beacon  = 2;     % which beacon is blocked
P.block_att     = 0.1;   % remaining direct-path amplitude (0.1 = -20 dB)

%% Processing (Section 3.5)
P.D_cal_pos   = [0.5 0.5];  % calibration position of the tag, m
P.tmpl_pre    = 0.1e-3;     % template starts this long before the arrival, s
P.tmpl_post   = 0.8e-3;     % extra length after the transmitted signal, s
P.thr_frac    = 0.3;        % first-arrival threshold, fraction of envelope max
P.res_thr     = 0.02;       % 4th-beacon residual limit, m
P.Tstop_extra = 1.5e-3;     % record length beyond the longest path, s
P.maxDelay    = round(30e-3*P.fsim); % longest path the model can hold (30 ms ~ 10 m)
end
