% Sections 3.6.2 and 4.11: simulation with the Simulink model, matched to the hardware, compared with S4 and S9
clear; close all
cd(fileparts(mfilename('fullpath')));   % work in the folder of this script (model files and saved results)
ENGINE = 'simulink';    % 'simulink' = records from the .slx model, 'matlab' = same model as code
QUICK  = true;            % true: skip the slow extra tests (geometry errors, noise sweep) -> about 2 minutes
                          % the Simulink records are saved after the first run, so later runs skip the model
rng(1);
outDir = 'results_sim_vs_real'; if ~exist(outDir, 'dir'), mkdir(outDir); end

% ---------------- hardware and measurement settings ----------------
P = ips_default_params();
P.Q_tx = 65;              % fitted: simulated -10 dB width of signal A = measured 1.46 kHz
fs = 500e3; Nrec = 4000; temp = 22; c = 331.3 + 0.606*temp;
nBurst = 20; nCal = 50;
ampA_cal = 121;           % measured peak of signal A, beacon 1, grid centre (counts)
noiseLab = 2.3; noiseRoom = 3.5;   % measured noise std (counts)

% lab 1 x 1 m (S4): fitted beacon positions (Table 4.13), height 1.037 m
LAB_LAYOUT = 'nominal';   % 'nominal' = beacons at the exact corners of the 1 x 1 m square
                          % 'fitted'  = beacon positions fitted from the real measurements (Table 4.13)
if strcmpi(LAB_LAYOUT, 'nominal')
    LAB.B = [0 0; 1 0; 0 1; 1 1];
else
    LAB.B = [0.043 0.079; 1.003 0.018; 0.020 0.985; 0.972 0.964];
end
LAB.z = 1.037;
[gx, gy] = meshgrid(0:0.25:1); LAB.pts = [gx(:) gy(:)]; LAB.P0 = [0.5 0.5];
LAB.noise = noiseLab;
LAB.gain = [127 139 35 157]/127;   % relative beacon gains: measured centre peaks, clean calibration (S6)
% real room (S9): tape fit, transmitter on the table 0.775 m below the beacons
ROOM_LAYOUT = 'nominal';  % 'nominal' = beacons at the exact corners of a 2.5 x 2.5 m square
                          % 'tape'    = beacon positions measured with the tape in the real room
if strcmpi(ROOM_LAYOUT, 'nominal')
    ROOM.B = [0 0; 2.5 0; 0 2.5; 2.5 2.5];
else
    ROOM.B = [0 0; 2.52 0; -0.01 2.65; 2.67 2.60];
end
ROOM.z = 0.775;
ROOM.pts = [1.25 0.50; 0.50 0.50; 0.50 0.25; 0.50 2.00; 2.00 1.25; 1.25 0.25; 0.50 1.25; 2.00 2.00];
ROOM.P0 = [1.25 1.25]; ROOM.noise = noiseRoom;
ampRoom = 30;             % measured burst amplitude at the room centre (about +-30 counts, Section 4.9.2)

% measured results (Chapter 4) for the comparison
MEAS.labRMSE  = struct('A', 7.5, 'D', 5.9);       % M6, S4, 25 points (mm)
MEAS.roomMed  = struct('A', 104, 'D', 91);        % M6, S9 (mm)
MEAS.roomBeac = [3 3 3 3 4 3 3 3];                % beacons detected by M6 (signal A)

% ---------------- received signals from the Simulink model (noise-free) ----------------
P.fs_adc = fs; P.engine = ENGINE; P.refl_on = false; P.block_on = false;
F  = ips_filters(P);
sigs = {'A', 'burst'; 'D', 'mseq'};
if strcmpi(ENGINE, 'simulink')
    mdl = 'ips_ultrasound_model';
    if ~bdIsLoaded(mdl)
        if exist([mdl '.slx'], 'file'), load_system(mdl); else, build_ips_model(); end
    end
    set_param(mdl, 'FastRestart', 'off');
    % speed: 1 MHz simulation rate (2 steps per ADC sample, delay step 0.34 mm) instead of 5 MHz,
    % and Fast Restart (the model is compiled once per signal instead of for every run)
    P.fsim = 1e6;  P.maxDelay = round(30e-3*P.fsim);
    F = ips_filters(P);
end
cacheFile = fullfile(outDir, ['model_records_' ENGINE '_' LAB_LAYOUT '_' ROOM_LAYOUT '.mat']);
if isfile(cacheFile)
    load(cacheFile, 'CL'); fprintf('Model records loaded from %s (delete it to run the model again)\n', cacheFile);
else
    fprintf('Running the model (%s) for every transmitter position ...\n', ENGINE);
    for s = 1:2
        CL.LAB.(sigs{s,1})  = model_records(LAB,  sigs{s,2}, P, F, Nrec);
        CL.ROOM.(sigs{s,1}) = model_records(ROOM, sigs{s,2}, P, F, Nrec);
    end
    save(cacheFile, 'CL');
end
Pa = P; Pa.fsim = fs; Fa = ips_filters(Pa);          % beacon filter at the ADC rate (noise shape)
gNoise = 1/sqrt(Fa.noise_gain);
iC = find(all(abs(LAB.pts - LAB.P0) < 1e-9, 2));      % grid centre (0.5, 0.5)

% amplitude scale: signal A, beacon 1, lab centre = 121 counts
K = ampA_cal / max(abs(CL.LAB.A.pts(:,1,iC)));
for s = 1:2
    wid.(sigs{s,1}) = width10(CL.LAB.(sigs{s,1}).pts(:,1,iC), fs);
end
fprintf('Simulated -10 dB width: A %.2f kHz (measured 1.46), D %.2f kHz (measured 1.77)\n', wid.A, wid.D);
fprintf('Simulated peak at beacon 1, centre: A %.0f counts (set to 121), D %.0f counts (measured 93)\n', ...
        ampA_cal, K*max(abs(CL.LAB.D.pts(:,1,iC))));
% room: same model, amplitude set from the measured centre capture (transmitter repaired, other setup)
pk = K*max(abs(CL.ROOM.A.cal), [], 1);
ROOM.gain = ampRoom/mean(pk)*[1 1 1 1];
fprintf('Room centre: model before scaling %.0f counts, set to the measured %d counts (factor %.2f)\n\n', ...
        mean(pk), ampRoom, ROOM.gain(1));

% ================= 1) lab grid and room: arrivals with noise =================
for s = 1:2
    sg = sigs{s,1};
    LABr.(sg)  = simulate_setup(LAB,  CL.LAB.(sg),  K, nBurst, nCal, gNoise, Fa, 0, fs);
    ROOMr.(sg) = simulate_setup(ROOM, CL.ROOM.(sg), K, nBurst, nCal, gNoise, Fa, 0, fs);
end

% position errors with exactly known geometry (noise only)
for s = 1:2
    sg = sigs{s,1};
    eL.(sg) = pos_errors(LABr.(sg),  LAB,  LAB.B,  c);
    eR.(sg) = pos_errors(ROOMr.(sg), ROOM, ROOM.B, c);
end

if ~QUICK
% ================= 2) geometry errors (Monte Carlo) =================
% Same simulated arrivals; only the geometry assumed by the processing is wrong.
%   beacon : every beacon coordinate off by sigma (random, normal)
%   calib  : true calibration position off by sigma (random direction)
%   truth  : every true test position off by sigma (random, normal)
sigB = [0 5 10 20 50 100]*1e-3; nMC = 200;
labMC = zeros(numel(sigB), 2);  room = struct();
for s = 1:2
    sg = sigs{s,1};
    room.(sg) = zeros(numel(sigB), 3);
    for q = 1:numel(sigB)
        a = zeros(nMC,1); b = zeros(nMC,3);
        for m = 1:nMC
            e1 = pos_errors(LABr.(sg), LAB, LAB.B + sigB(q)*randn(4,2), c);  a(m) = sqrt(mean(e1.^2));
            e  = pos_errors(ROOMr.(sg), ROOM, ROOM.B + sigB(q)*randn(4,2), c);  b(m,1) = median(e(~isnan(e)));
            th = 2*pi*rand; Rc = ROOMr.(sg);
            Rc.Tcal = Rc.Tcal + (dist3(ROOM.B, ROOM.P0 + sigB(q)*[cos(th) sin(th)], ROOM.z) - dist3(ROOM.B, ROOM.P0, ROOM.z))'/c;
            e  = pos_errors(Rc, ROOM, ROOM.B, c);                              b(m,2) = median(e(~isnan(e)));
            St = ROOM; St.ptsTrue = ROOM.pts + sigB(q)*randn(size(ROOM.pts));
            e  = pos_errors(ROOMr.(sg), St, ROOM.B, c);                        b(m,3) = median(e(~isnan(e)));
        end
        labMC(q,s) = median(a); room.(sg)(q,:) = median(b, 1);
    end
end

end

% ================= print comparison =================
fprintf('==================== SIMULATION vs MEASUREMENT ====================\n');
fprintf('1 x 1 m grid, RMSE (mm)            sim (noise only)   measured\n');
fprintf('   signal A                          %8.1f        %8.1f\n', 1e3*rms(eL.A), MEAS.labRMSE.A);
fprintf('   signal D                          %8.1f        %8.1f\n', 1e3*rms(eL.D), MEAS.labRMSE.D);
fprintf('Room, median error (mm)\n');
fprintf('   signal A                          %8.1f        %8.1f\n', 1e3*median(eR.A(~isnan(eR.A))), MEAS.roomMed.A);
fprintf('   signal D                          %8.1f        %8.1f\n', 1e3*median(eR.D(~isnan(eR.D))), MEAS.roomMed.D);
fprintf('Room, beacons detected per point (signal A)\n');
for i = 1:size(ROOM.pts,1)
    fprintf('   (%.2f, %.2f)   sim %d   measured %d   farthest beacon %.2f m\n', ROOM.pts(i,:), ...
        sum(~isnan(ROOMr.A.T(i,:))), MEAS.roomBeac(i), max(dist3(ROOM.B, ROOM.pts(i,:), ROOM.z)));
end
if ~QUICK
fprintf('\nGeometry errors (same arrivals, wrong geometry in the processing), mm\n');
fprintf('   error   lab RMSE A/D (beacons) | room median A: beacons  calib  truth | D: beacons  calib  truth\n');
for q = 1:numel(sigB)
    fprintf('   %5.0f      %5.1f / %5.1f        |        %6.1f  %6.1f %6.1f |    %6.1f  %6.1f %6.1f\n', ...
        1e3*sigB(q), 1e3*labMC(q,:), 1e3*room.A(q,:), 1e3*room.D(q,:));
end
fprintf('   beacon-position error that gives the measured lab RMSE: A %.0f mm, D %.0f mm\n', ...
    1e3*equiv(sigB, labMC(:,1), MEAS.labRMSE.A/1e3), 1e3*equiv(sigB, labMC(:,2), MEAS.labRMSE.D/1e3));
fprintf('   error that alone gives the measured room median (A / D): beacons %.0f / %.0f mm, calib %.0f / %.0f mm, truth %.0f / %.0f mm\n', ...
    1e3*equiv(sigB, room.A(:,1), MEAS.roomMed.A/1e3), 1e3*equiv(sigB, room.D(:,1), MEAS.roomMed.D/1e3), ...
    1e3*equiv(sigB, room.A(:,2), MEAS.roomMed.A/1e3), 1e3*equiv(sigB, room.D(:,2), MEAS.roomMed.D/1e3), ...
    1e3*equiv(sigB, room.A(:,3), MEAS.roomMed.A/1e3), 1e3*equiv(sigB, room.D(:,3), MEAS.roomMed.D/1e3));
T = table(sigB'*1e3, 1e3*labMC(:,1), 1e3*labMC(:,2), 1e3*room.A(:,1), 1e3*room.A(:,2), 1e3*room.A(:,3), ...
    1e3*room.D(:,1), 1e3*room.D(:,2), 1e3*room.D(:,3), 'VariableNames', {'error_mm','lab_rmse_A_beacons', ...
    'lab_rmse_D_beacons','room_med_A_beacons','room_med_A_calib','room_med_A_truth', ...
    'room_med_D_beacons','room_med_D_calib','room_med_D_truth'});
writetable(T, fullfile(outDir, 'sim_vs_real.csv'));
end


cA = [0.85 0.2 0.1];

% ================= figures for Section 3.6: error of every point, signals A and D =================
% (Simulink model, nominal beacons, noise only; same style as the comparison figures of Section 4.11)
cm = ylgnbu(64); pxR = [0.115 0.505];
% 1 x 1 m grid
eLA = 1e3*eL.A; eLD = 1e3*eL.D; cmax = max([eLA; eLD]);
f2 = figure('Color', 'w', 'Position', [80 80 900 430]);
a1 = error_panel([pxR(1) 0.15 0.35 0.68], LAB.B, LAB.pts, [], eLA, cmax, cm, ...
                 sprintf('(a) Signal A (burst), RMSE %.1f mm', rms(eLA)), [-0.2 1.25], 0:0.25:1, 0.055, true);
a2 = error_panel([pxR(2) 0.15 0.35 0.68], LAB.B, LAB.pts, [], eLD, cmax, cm, ...
                 sprintf('(b) Signal D (m-sequence), RMSE %.1f mm', rms(eLD)), [-0.2 1.25], 0:0.25:1, 0.055, false);
add_colorbar(a2, [pxR(2) 0.15 0.35 0.68]);
savepng(f2, fullfile(outDir, 'fig_sim_grid.png'));
% room 2.5 x 2.5 m, same points as the real room test
eRA = 1e3*eR.A; eRD = 1e3*eR.D; cmax = max([eRA; eRD]);
f7 = figure('Color', 'w', 'Position', [80 80 900 430]);
a1 = error_panel([pxR(1) 0.15 0.35 0.68], ROOM.B, ROOM.pts, ROOM.P0, eRA, cmax, cm, ...
                 sprintf('(a) Signal A (burst), median %.1f mm', median(eRA(~isnan(eRA)))), [-0.35 3.0], 0:0.5:2.5, 0.12, true);
a2 = error_panel([pxR(2) 0.15 0.35 0.68], ROOM.B, ROOM.pts, ROOM.P0, eRD, cmax, cm, ...
                 sprintf('(b) Signal D (m-sequence), median %.1f mm', median(eRD(~isnan(eRD)))), [-0.35 3.0], 0:0.5:2.5, 0.12, false);
add_colorbar(a2, [pxR(2) 0.15 0.35 0.68]);
savepng(f7, fullfile(outDir, 'fig_sim_room.png'));
fprintf('Saved fig_sim_grid.png (1 x 1 m) and fig_sim_room.png (room)\n');

% ================= bar graphs: simulation against measurement =================
f3 = figure('Color', 'w', 'Position', [80 80 1000 380]);
subplot(1,2,1);
Y = [1e3*rms(eL.A) MEAS.labRMSE.A; 1e3*rms(eL.D) MEAS.labRMSE.D; ...
     1e3*median(eR.A(~isnan(eR.A))) MEAS.roomMed.A; 1e3*median(eR.D(~isnan(eR.D))) MEAS.roomMed.D];
b = bar(Y); b(1).FaceColor = [0.6 0.75 0.9]; b(2).FaceColor = [0.2 0.2 0.2];
set(gca, 'YScale', 'log', 'XTickLabel', {'grid A','grid D','room A','room D'}); grid on
ylim([0.5 300]); ylabel('position error (mm)');
legend({'simulation (noise only)','measured'}, 'Location', 'northwest');
title('(a) Error: RMSE in the grid, median in the room', 'FontWeight', 'normal');
for i = 1:4
    text(i-0.15, Y(i,1)*1.25, sprintf('%.1f', Y(i,1)), 'HorizontalAlignment', 'center', 'FontSize', 8);
    text(i+0.15, Y(i,2)*1.25, sprintf('%.3g', Y(i,2)), 'HorizontalAlignment', 'center', 'FontSize', 8);
end
subplot(1,2,2);
nb = [sum(~isnan(ROOMr.A.T), 2) MEAS.roomBeac'];
b = bar(nb); b(1).FaceColor = [0.6 0.75 0.9]; b(2).FaceColor = [0.2 0.2 0.2];
lbl = arrayfun(@(i) sprintf('(%.2f, %.2f)', ROOM.pts(i,1), ROOM.pts(i,2)), 1:size(ROOM.pts,1), 'UniformOutput', false);
set(gca, 'XTickLabel', lbl, 'XTickLabelRotation', 30, 'YTick', 0:4); ylim([0 4.8]); grid on
ylabel('beacons detected (M6)'); legend({'simulation','measured'}, 'Location', 'northeast');
title('(b) Room: beacons detected per point (signal A)', 'FontWeight', 'normal');
savepng(f3, fullfile(outDir, 'fig_sim_vs_real_bars.png'));
fprintf('Saved fig_sim_vs_real_bars.png (comparison)\n');

% ================= Section 3.6: effect of noise on the received signal =================
% one beacon (B1), test point (0.25, 0.75), signal A, three noise levels
nzl = [2.3 20 80];                                   % counts RMS: measured lab noise, 9x, 35x
d1 = dist3(LAB.B(1,:), [0.25 0.75], LAB.z);
iP = find(all(abs(LAB.pts - [0.25 0.75]) < 1e-9, 2));
cl = K*LAB.gain(1)*CL.LAB.A.pts(:,1,iP);
tt = (0:Nrec-1)/fs*1e3;
f4 = figure('Color', 'w', 'Position', [80 80 760 560]);
for q = 1:3
    nz = nzl(q)*gNoise*filter(Fa.bB, Fa.aB, randn(Nrec+400,1)); nz = nz(401:end);
    xr = min(max(round(2048 + cl + nz), 0), 4095);
    tA = arr_m6(xr, fs);
    subplot(3,1,q); plot(tt, xr - 2048, 'Color', [0.3 0.3 0.3]); hold on; grid on
    xlim([0 8]); ylim([-400 400]); ylabel('ADC (counts)');
    if ~isnan(tA), plot([1 1]*tA*1e3, [-400 400], 'r-', 'LineWidth', 1.5); msg = sprintf('arrival found at %.2f ms', 1e3*tA);
    else, msg = 'no arrival found'; end
    title(sprintf('noise %.1f counts RMS (SNR %.0f dB): %s', nzl(q), 20*log10(max(abs(cl))/nzl(q)), msg), 'FontWeight', 'normal');
end
xlabel('time (ms)');
savepng(f4, fullfile(outDir, 'fig_sim_noise_signal.png'));

if ~QUICK
% ================= Section 3.6: effect of noise on the position error (1 x 1 m grid) =================
nAdd = [0 5 10 20 40 80 120];          % extra white noise added to the records (counts RMS)
rA = nan(size(nAdd)); rD = rA; okA = rA; okD = rA;
for q = 1:numel(nAdd)
    for s = 1:2
        sg = sigs{s,1};
        Rq = simulate_setup(LAB, CL.LAB.(sg), K, nBurst, nCal, gNoise, Fa, nAdd(q), fs);
        e  = pos_errors(Rq, LAB, LAB.B, c);
        if s == 1, rA(q) = 1e3*rms(e); okA(q) = 100*mean(~isnan(e));
        else,      rD(q) = 1e3*rms(e); okD(q) = 100*mean(~isnan(e)); end
    end
    fprintf('noise +%3d counts: RMSE A %.1f mm (%3.0f %% of points), D %.1f mm (%3.0f %% of points)\n', ...
            nAdd(q), rA(q), okA(q), rD(q), okD(q));
end
f5 = figure('Color', 'w', 'Position', [80 80 900 360]);
subplot(1,2,1); hold on; grid on; box on
plot(nAdd, rA, '-o', 'Color', [0.85 0.2 0.1], 'LineWidth', 1.3);
plot(nAdd, rD, '-s', 'Color', [0 0.35 0.75], 'LineWidth', 1.3);
xlim([0 max(nAdd)]); xlabel('added noise (counts RMS)'); ylabel('position RMSE (mm)');
legend({'signal A (burst)','signal D (m-sequence)'}, 'Location', 'northwest');
title('(a) Error of the points that got a position', 'FontWeight', 'normal');
subplot(1,2,2); hold on; grid on; box on
plot(nAdd, okA, '-o', 'Color', [0.85 0.2 0.1], 'LineWidth', 1.3);
plot(nAdd, okD, '-s', 'Color', [0 0.35 0.75], 'LineWidth', 1.3);
xlim([0 max(nAdd)]); ylim([0 105]); xlabel('added noise (counts RMS)'); ylabel('grid points with a position (%)');
legend({'signal A (burst)','signal D (m-sequence)'}, 'Location', 'southwest');
title('(b) Points where at least 3 beacons were detected', 'FontWeight', 'normal');
savepng(f5, fullfile(outDir, 'fig_sim_noise_error.png'));
fprintf('Saved fig_sim_noise_error.png\n');
end
fprintf('Saved fig_sim_noise_signal.png (Section 3.6)\n');


% the measured and simulated room signals are compared in sim_room_compare.m


% =========================== functions ===========================
function p = positions(R, S, Bproc, c)
  off = R.Tcal - dist3(Bproc, S.P0, S.z)'/c;  p = nan(size(S.pts,1), 2);
  for i = 1:size(S.pts,1)
    ok = ~isnan(R.T(i,:)) & ~isnan(off);
    if sum(ok) >= 3, p(i,:) = trilat(Bproc(ok,:), S.z, c*(R.T(i,ok) - off(ok))', S.P0); end
  end
end

function ax = error_panel(pos, B, pts, P0, e, cmax, cm, ttl, lims, tks, dx, showY)
% one map: beacons, calibration point, every test point coloured by its position error (mm) with the value
  ax = axes('Position', pos); hold on; box on; grid on
  plot(B([1 2 4 3 1],1), B([1 2 4 3 1],2), ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.2);
  plot(B(:,1), B(:,2), 's', 'Color', 'k', 'MarkerFaceColor', 'k', 'MarkerSize', 9);
  c0 = mean(B, 1); sp = max(B(:)) - min(B(:));
  for b = 1:4
    text(B(b,1) + 0.09*sp*sign(B(b,1) - c0(1)), B(b,2) + 0.10*sp*sign(B(b,2) - c0(2)), sprintf('B%d', b), ...
         'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'Tag', 'barLabel', 'FontSize', 9);
  end
  if ~isempty(P0), plot(P0(1), P0(2), 'd', 'Color', [0 0.5 0], 'MarkerFaceColor', [0 0.5 0], 'MarkerSize', 8); end
  ok = ~isnan(e);
  scatter(pts(ok,1), pts(ok,2), 60, e(ok), 's', 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.8);
  if any(~ok), plot(pts(~ok,1), pts(~ok,2), 's', 'Color', [0.5 0.5 0.5], 'MarkerSize', 8, 'LineWidth', 1.2); end
  for i = 1:size(pts, 1)
    if isnan(e(i)), str = 'no pos.'; else, str = sprintf('%.1f', e(i)); end
    text(pts(i,1) + dx, pts(i,2), str, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
         'Tag', 'barLabel', 'FontSize', 8, 'FontWeight', 'bold');
  end
  colormap(cm); caxis([0 cmax]);
  axis equal; xlim(lims); ylim(lims); set(gca, 'XTick', tks, 'YTick', tks);
  xlabel('x (m)');
  if showY, ylabel('y (m)'); else, set(gca, 'YTickLabel', {}); end
  title(ttl, 'FontWeight', 'normal');
end

function add_colorbar(ax, pos)
% one colour bar on the right of the second map
  cb = colorbar(ax, 'EastOutside');
  set(ax, 'Position', pos);
  set(cb, 'Position', [0.87 pos(2) 0.025 pos(4)]);
  ylabel(cb, 'position error (mm)');
end

function cm = ylgnbu(n)
  a = [255 255 217; 199 233 180; 127 205 187; 65 182 196; 29 145 192; 34 94 168; 12 44 132]/255;
  cm = interp1(linspace(0, 1, size(a,1)), a, linspace(0, 1, n));
end

function savepng(f, fn)
  save_big(f, fn);                                      % bigger text and lines, 600 dpi
end

function d = dist3(B, p, z)
  d = sqrt(sum((B - p).^2, 2) + z^2);
end

function C = model_records(S, sigtype, P, F, Nrec)
% noise-free ADC records (counts, bias removed) of all 4 beacons from the model,
% for the calibration point (C.cal) and every test point (C.pts)
  P.B = S.B; P.h = S.z; P.D_cal_pos = S.P0;
  tx = ips_make_waveform(sigtype, P); P.tx_dur = numel(tx)/P.fsim;
  LSB = P.Vref/2^P.nbits;
  pos = [S.P0; S.pts];
  C.pts = zeros(Nrec, 4, size(S.pts,1));
  useSL = isfield(P, 'engine') && strcmpi(P.engine, 'simulink');
  if useSL, mdl = 'ips_ultrasound_model'; set_param(mdl, 'FastRestart', 'off'); end
  for i = 1:size(pos,1)
    rx = ips_run_once(P, F, tx, pos(i,:), i, false);        % noise off
    if useSL && i == 1, set_param(mdl, 'FastRestart', 'on'); x1 = rx; end
    if useSL && i == 2 && isequal(size(rx), size(x1)) && max(abs(rx(:) - x1(:))) == 0
      warning('Fast Restart did not update the model inputs - running without it (slower).');
      set_param(mdl, 'FastRestart', 'off');
      rx = ips_run_once(P, F, tx, pos(i,:), i, false);
    end
    x  = (rx - P.Vbias)/LSB;
    x  = [x; zeros(max(0, Nrec - size(x,1)), 4)]; x = x(1:Nrec, :);
    if i == 1, C.cal = x; else, C.pts(:,:,i-1) = x; end
    fprintf('.');
  end
  if useSL, set_param(mdl, 'FastRestart', 'off'); end
  fprintf('\n');
end

function R = simulate_setup(S, C, K, nBurst, nCal, gN, Fa, addNoise, fs)
% arrivals (median of the bursts) at the calibration point and at every test point
  nP = size(S.pts,1); R.T = nan(nP,4); R.snr = nan(nP,4); R.dist = nan(nP,4);
  R.Tcal = nan(1,4);
  for b = 1:4
    g = K*S.gain(b);
    R.Tcal(b) = med_arrival(g*C.cal(:,b), nCal, S.noise, gN, Fa, addNoise, fs);
    for i = 1:nP
      R.dist(i,b) = dist3(S.B(b,:), S.pts(i,:), S.z);
      [R.T(i,b), R.snr(i,b)] = med_arrival(g*C.pts(:,b,i), nBurst, S.noise, gN, Fa, addNoise, fs);
    end
  end
end

function [T, snr] = med_arrival(clean, nB, sig, gN, Fa, addNoise, fs)
  t = nan(nB,1); s = nan(nB,1);
  for k = 1:nB
    nz = sig*gN*filter(Fa.bB, Fa.aB, randn(numel(clean)+400,1)); nz = nz(401:end);
    x  = round(2048 + clean + nz + addNoise*randn(size(clean)));
    x  = min(max(x, 0), 4095);
    [t(k), s(k)] = arr_m6(x, fs);
  end
  ok = ~isnan(t); snr = median(s);
  if sum(ok) >= nB/2, T = median(t(ok)); else, T = NaN; end
end

function e = pos_errors(R, S, Bproc, c)
% centre calibration with the beacon positions used by the processing (Bproc)
  off = R.Tcal - dist3(Bproc, S.P0, S.z)'/c;
  e = nan(size(S.pts,1),1);
  for i = 1:size(S.pts,1)
    ok = ~isnan(R.T(i,:)) & ~isnan(off);
    if sum(ok) < 3, continue; end
    d = c*(R.T(i,ok) - off(ok))';
    p = trilat(Bproc(ok,:), S.z, d, S.P0);
    if isfield(S, 'ptsTrue'), e(i) = norm(p - S.ptsTrue(i,:)); else, e(i) = norm(p - S.pts(i,:)); end
  end
end

function s = equiv(sigB, y, target)
% beacon-position error at which the simulated error reaches the measured one
  s = NaN;
  for q = 2:numel(sigB)
    if y(q) >= target && y(q-1) < target
      s = sigB(q-1) + (target - y(q-1))*(sigB(q) - sigB(q-1))/(y(q) - y(q-1)); return
    end
  end
  if y(1) >= target, s = 0; end
end

function w = width10(r, fs)
  n = 2^14; Y = abs(fft(r, n)); Y = Y(1:n/2); f = (0:n/2-1)*fs/n;
  k = find(20*log10(Y/max(Y)) > -10); w = (f(k(end)) - f(k(1)))/1e3;
end

function v = rms(x)
  x = x(~isnan(x)); v = sqrt(mean(x.^2));
end

function [t, snr, env, thr] = arr_m6(x, fs)     % M6: same as analyse_room.m
  x = double(x(:)); n = numel(x); L = round(0.6e-3*fs); m = (0:L-1)';
  tp = sin(2*pi*40e3*m/fs) .* (0.5 - 0.5*cos(2*pi*m/(L-1))); tp = tp/norm(tp);
  h = zeros(n,1); h(1) = 1; h(2:n/2) = 2; h(n/2+1) = 1;
  i1 = round(0.4e-3*fs); i2 = round(2.0e-3*fs);
  y = x - mean(x(i1:i2));
  env = abs(ifft(fft(filter(flipud(tp), 1, y)).*h));
  nzw = env(i1+L:i2); thr = mean(nzw) + 8*std(nzw);
  snr = 20*log10(max(env(i2:end))/sqrt(mean(nzw.^2))); t = NaN; j = i2;
  while j < n
    jj = find(env(j:end) > thr, 1); if isempty(jj), return; end
    j = j + jj - 1; k = j;
    while k < n && env(k+1) >= env(k), k = k + 1; end
    if env(k) > 1.3*thr
      j50 = find(env(1:k) < 0.5*env(k), 1, 'last') + 1;
      if isempty(j50) || j50 < 2, j50 = max(j, 2); end
      e0 = env(j50-1); e1 = env(j50);
      t = ((j50 - 1) + (0.5*env(k) - e0)/max(e1 - e0, eps))/fs;
      return
    end
    j = k + L;
  end
end

function p = trilat(B2, z, d, p)
  for it = 1:30
    dx = p(1) - B2(:,1); dy = p(2) - B2(:,2);
    rr = sqrt(dx.^2 + dy.^2 + z^2);
    J  = [dx./rr, dy./rr];
    dp = -(J \ (rr - d));
    p  = p + dp';
    if norm(dp) < 1e-7, break; end
  end
end

% save the figure 17 cm wide with big text and lines
function save_big(f, fn)
  big_style(f);
  if exist('exportgraphics', 'file') == 2
    exportgraphics(f, fn, 'Resolution', 600, 'BackgroundColor', 'white');
  else
    print(f, fn, '-dpng', '-r600');
  end
end

function big_style(f)
  W   = fig_width_cm();   % figure width on paper, cm (set in fig_width_cm at the end of the file)
  FS  = 12;     % axis numbers, legend, text in the plot, pt
  FSL = 13;     % axis titles (x and y), pt, bold
  TFS = 11;     % plot title above a plot, pt, not bold (RTU: better none, see KEEP_TITLES)
  LW  = 1.5;    % line width (thin enough to see the results clearly)
  MS  = 6;      % marker size
  KEEP_TITLES = true;   % false = delete the titles inside the figure (RTU: the title is the Word caption)
  ax = findall(f, 'Type', 'axes');
  tg = get(ax, 'Tag');  if ~iscell(tg), tg = {tg}; end                % one name per plot
  tg = lower(tg(:));
  ax = ax(~ismember(tg, {'legend', 'colorbar'}));                     % only the real plots
  % 1) printed size: 17 cm wide (fig_width_cm), same shape as before, a little taller for the bigger text
  set(f, 'Units', 'pixels');  p = get(f, 'Position');
  nr = 1;
  if ~isempty(ax)
    pa = cell2mat(get(ax, {'Position'}));  nr = numel(unique(round(pa(:,2)*20)));   % rows of plots
  end
  H = min(max(W*p(4)/p(3)*(1 + 0.06*nr), 6.5), 17);
  set(f, 'Units', 'centimeters');  q = get(f, 'Position');
  set(f, 'Position', [q(1) q(2) W H], 'Color', 'w', 'PaperUnits', 'centimeters', ...
      'PaperPosition', [0 0 W H], 'PaperSize', [W H]);
  % 2) axis numbers and axis titles
  for k = 1:numel(ax)
    % clear axes: black axis lines 1.2 thick, longer ticks, visible grid, bold axis titles
    set(ax(k), 'FontSize', FS, 'LineWidth', 1.2, 'XColor', 'k', 'YColor', 'k', 'TickDir', 'in', ...
        'TickLength', [0.015 0.025], 'Box', 'on');
    try, set(ax(k), 'GridAlpha', 0.3, 'MinorGridAlpha', 0.12, 'GridColor', [0.3 0.3 0.3]); catch, end
    try, set(ax(k), 'LabelFontSizeMultiplier', FSL/FS, 'TitleFontSizeMultiplier', FSL/FS); catch, end
    set([get(ax(k), 'XLabel') get(ax(k), 'YLabel')], 'FontWeight', 'bold', 'Color', 'k');   % axis titles big and bold
    set(get(ax(k), 'Title'), 'FontWeight', 'normal', 'FontSize', TFS, 'Color', 'k');          % plot title small, not bold
    try, set(get(ax(k), 'Toolbar'), 'Visible', 'off'); catch, end
    if ~KEEP_TITLES, title(ax(k), ''); end
  end
  if ~KEEP_TITLES, try, delete(findall(f, 'Type', 'subplottext')); catch, end, end
  % 3) legends, colour bars, text inside the plots: not smaller than 11 pt
  for o = findall(f, 'Type', 'legend')'
    set(o, 'FontSize', FS - 1);  try, set(o, 'Box', 'on', 'Color', 'w', 'EdgeColor', [0.4 0.4 0.4]); catch, end
  end
  for o = findall(f, 'Type', 'colorbar')', set(o, 'FontSize', FS); end
  for o = findall(f, 'Type', 'text')'                 % (numbers on bars keep their own size)
    if ~strcmp(get(o, 'Tag'), 'barLabel') && get(o, 'FontSize') < FS, set(o, 'FontSize', FS); end
  end
  for o = findall(f, 'Type', 'subplottext')', set(o, 'FontSize', TFS + 1, 'FontWeight', 'normal'); end   % sgtitle
  % 4) thicker lines and bigger markers (long waveforms stay thinner so they do not become a block)
  for o = findall(f, 'Type', 'line')'
    n = numel(get(o, 'XData'));  wmin = LW;  if n > 400, wmin = 1.0; end
    if ~strcmp(get(o, 'LineStyle'), 'none') && get(o, 'LineWidth') < wmin, set(o, 'LineWidth', wmin); end
    if ~strcmp(get(o, 'Marker'), 'none')
      if get(o, 'MarkerSize') < MS, set(o, 'MarkerSize', MS); end
      if strcmp(get(o, 'LineStyle'), 'none') && get(o, 'LineWidth') < 1.5, set(o, 'LineWidth', 1.5); end
      mf = get(o, 'MarkerFaceColor');                      % colourful: fill the markers
      if ischar(mf) && strcmp(mf, 'none') && ~any(strcmp(get(o, 'Marker'), {'+', 'x', '*', '.'}))
        cl = get(o, 'Color');  set(o, 'MarkerFaceColor', 0.35 + 0.65*cl, 'MarkerEdgeColor', cl);
      end
    end
  end
  for t = {'stair', 'errorbar', 'constantline'}
    for o = findall(f, 'Type', t{1})', if get(o, 'LineWidth') < LW, set(o, 'LineWidth', LW); end, end
  end
  for o = findall(f, 'Type', 'quiver')',  if get(o, 'LineWidth') < 1.3, set(o, 'LineWidth', 1.3); end, end
  for o = findall(f, 'Type', 'scatter')', if get(o, 'SizeData') < 40, set(o, 'SizeData', 40); end, end
  for o = findall(f, 'Type', 'bar')', set(o, 'EdgeColor', [0.15 0.15 0.15], 'LineWidth', 0.8); end   % clear bar edges
  drawnow;
  % 5) no overlapping numbers or titles: fewer axis numbers where they are too close,
  %    long titles in two lines (the plot itself is not changed)
  cw = 0.5*FS/72*2.54;                                   % width of one character, cm
  for k = 1:numel(ax)
    u = get(ax(k), 'Units');  set(ax(k), 'Units', 'centimeters');  pc = get(ax(k), 'Position');  set(ax(k), 'Units', u);
    thin_ticks(ax(k), 'Y', pc(4), 1.6*cw);
    if strcmp(get(ax(k), 'XScale'), 'log')
      thin_ticks(ax(k), 'X', pc(3), 5*cw);                % numbers like 10^4
    else
      xt = get(ax(k), 'XTickLabel');  if ischar(xt), xt = cellstr(xt); end
      L = 2*cw;  if ~isempty(xt), L = (max(cellfun(@numel, xt)) + 1)*cw; end
      r = 0;  try, r = get(ax(k), 'XTickLabelRotation'); catch, end
      if r == 0, thin_ticks(ax(k), 'X', pc(3), L); end
    end
    t = get(ax(k), 'Title');  s = get(t, 'String');
    if ischar(s) && size(s, 1) == 1 && numel(s)*cw*TFS/FS*1.05 > pc(3)
      sp = strfind(s, ' ');  sc = [strfind(s, ', ') strfind(s, ': ')] + 1;   % spaces; spaces after , or :
      sc = sc(abs(sc - numel(s)/2) < 0.2*numel(s));                       % a comma near the middle is best
      if ~isempty(sc), sp = sc; end
      if ~isempty(sp)
        [~, i] = min(abs(sp - numel(s)/2));  i = sp(i);
        set(t, 'String', {strtrim(s(1:i)), strtrim(s(i+1:end))});
      end
    end
  end
  % (titles stay where MATLAB puts them; the ticks are inside the box, so they do not touch)
  % 6) bar charts with a legend inside: make the y axis higher, only as much as needed,
  %    so the legend does not cover the bars (or the numbers on them) that are under it
  for k = 1:numel(ax)
    try
      br = findobj(ax(k), 'Type', 'bar');  lg = [];  try, lg = get(ax(k), 'Legend'); catch, end
      if isempty(br) || isempty(lg), continue; end
      loc = lower(get(lg, 'Location'));
      if ~any(strcmp(loc, {'north','northeast','northwest','best'})), continue; end
      drawnow;
      set(lg, 'Units', 'normalized');  ql = get(lg, 'Position');           % in the figure
      u = get(ax(k), 'Units');  set(ax(k), 'Units', 'normalized');  pa = get(ax(k), 'Position');
      set(ax(k), 'Units', 'centimeters');  pc = get(ax(k), 'Position');  set(ax(k), 'Units', u);
      x0 = (ql(1) - pa(1))/pa(3);  x1 = (ql(1) + ql(3) - pa(1))/pa(3);   % legend, part of the plot width
      yb = (ql(2) - pa(2))/pa(4);                                          % bottom of the legend
      xl = get(ax(k), 'XLim');  yl = get(ax(k), 'YLim');  isLog = strcmp(get(ax(k), 'YScale'), 'log');
      xs = [];  ys = [];
      for j = 1:numel(br)
        if isprop(br(j), 'XEndPoints'), xx = get(br(j), 'XEndPoints'); else, xx = get(br(j), 'XData'); end
        xs = [xs xx(:)'];  yy = get(br(j), 'YData');  ys = [ys yy(:)']; %#ok<AGROW>
      end
      xn = (xs - xl(1))/diff(xl);  sel = xn > x0 - 0.06 & xn < x1 + 0.06 & ~isnan(ys) & ys > 0;
      if ~any(sel), continue; end
      tx = findobj(ax(k), 'Type', 'text');  rot = any(arrayfun(@(t) get(t, 'Rotation') ~= 0, tx));
      if rot, lab = 7*0.5*FS/72*2.54/pc(4); else, lab = 1.6*FS/72*2.54/pc(4); end   % numbers above the bars
      if isempty(tx), lab = 0.02; end
      room = yb - 0.03 - lab;  ymax = max(ys(sel));
      if room > 0.2
        if isLog, l1 = log10(yl(1)); top = 10^(l1 + (log10(ymax) - l1)/room);
        else,     top = yl(1) + (ymax - yl(1))/room; end
        if top > yl(2), set(ax(k), 'YLim', [yl(1) top]); end
      end
    catch
    end
  end
  % 7) several colour bars in one row with the same label: keep the label only on the right one
  cb = findall(f, 'Type', 'colorbar');
  if numel(cb) > 1
    pcb = zeros(numel(cb), 2);
    for k = 1:numel(cb), set(cb(k), 'Units', 'normalized'); q = get(cb(k), 'Position'); pcb(k,:) = q(1:2); end
    for k = 1:numel(cb)
      right = abs(pcb(:,2) - pcb(k,2)) < 0.05 & pcb(:,1) > pcb(k,1) + 0.05;
      if any(right), try, cb(k).Label.String = ''; catch, end, end
    end
  end
  % 8) a legend above the plot ('northoutside') together with a title: MATLAB puts both in the same
  %    place. The plot box is made a little lower, the legend goes just above the box and the
  %    title above the legend (only for the top plot of a figure).
  set(f, 'Units', 'centimeters');  q = get(f, 'Position');  Hf = q(4);
  for k = 1:numel(ax)
    try
      lg = ax_legend(ax(k), f);
      if isempty(lg) || ~strcmpi(get(lg, 'Location'), 'northoutside'), continue; end
      t = get(ax(k), 'Title');  s = get(t, 'String');
      if iscell(s), s = strjoin(s, ''); end
      if isempty(strtrim(s)), continue; end                % no title: nothing to do
      u = get(ax(k), 'Units');  set(ax(k), 'Units', 'centimeters');  p = get(ax(k), 'Position');
      higher = false;                                      % is there another plot above this one?
      for j = [1:k-1 k+1:numel(ax)]
        uj = get(ax(j), 'Units');  set(ax(j), 'Units', 'centimeters');  pj = get(ax(j), 'Position');
        set(ax(j), 'Units', uj);
        if pj(2) > p(2) + 0.5*p(4) && pj(1) < p(1) + p(3) && pj(1) + pj(3) > p(1), higher = true; end
      end
      if higher, set(ax(k), 'Units', u); continue; end
      drawnow;
      set(lg, 'Units', 'centimeters');  lp = get(lg, 'Position');
      set(t, 'Units', 'centimeters');  e = get(t, 'Extent');  th = e(4);
      g1 = 0.15;  g2 = 0.2;  mt = 0.15;                    % gaps: box-legend, legend-title, top, cm
      ti = get(ax(k), 'TightInset');                       % room the axis numbers and x title need (cm)
      nb = 0.3;  if ~isempty(get(get(ax(k), 'XLabel'), 'String')), nb = (FS + FSL)*1.3/72*2.54 + 0.3; end
      p(2) = max([p(2), ti(2) + 0.15, nb]);                % the x title must stay inside the figure
      top = Hf - mt - th - g2 - lp(4) - g1;                % new top of the plot box
      if top - p(2) < 3, set(ax(k), 'Units', u); continue; end   % (never make the plot too small)
      p(4) = top - p(2);
      set(lg, 'Position', [p(1) + (p(3) - lp(3))/2, top + g1, lp(3), lp(4)]);   % legend first (it frees
      set(ax(k), 'Position', p);                                                 % the plot), then the plot
      set(t, 'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
          'Position', [0.5, 1 + (g1 + lp(4) + g2)/p(4), 0]);              % (part of the plot height)
      set(ax(k), 'Units', u);
    catch
    end
  end
end

function thin_ticks(a, xy, lenCm, needCm)
  % keep every 2nd (3rd ...) number on an axis when the numbers are closer than needCm
  if ~strcmp(get(a, [xy 'TickMode']), 'auto') || ~strcmp(get(a, [xy 'TickLabelMode']), 'auto'), return; end
  tk = get(a, [xy 'Tick']);  lim = get(a, [xy 'Lim']);
  if numel(tk) < 3, return; end
  v = tk;  if strcmp(get(a, [xy 'Scale']), 'log'), v = log10(tk); lim = log10(lim); end
  gap = lenCm*mean(diff(v))/diff(lim);                   % distance between two numbers, cm
  if gap >= needCm, return; end
  st = ceil(needCm/gap);  i0 = find(abs(v) < 1e-12, 1);   % keep 0 (or 10^0) if it is there
  if isempty(i0), i0 = 1; end
  keep = mod((1:numel(tk)) - i0, st) == 0;
  set(a, [xy 'Tick'], tk(keep));
end

function lg = ax_legend(a, f)
  % the legend of plot a (MATLAB: the Legend property; Octave: the legend box nearest to the top of a)
  lg = [];  try, lg = get(a, 'Legend'); catch, end
  if ~isempty(lg), return; end
  L = findall(f, 'Tag', 'legend');  if isempty(L), return; end
  u = get(a, 'Units');  set(a, 'Units', 'normalized');  p = get(a, 'Position');  set(a, 'Units', u);
  best = inf;
  for l = L(:)'
    ul = get(l, 'Units');  set(l, 'Units', 'normalized');  q = get(l, 'Position');  set(l, 'Units', ul);
    cx = q(1) + q(3)/2;
    if cx < p(1) || cx > p(1) + p(3), continue; end
    d = abs(q(2) - (p(2) + p(4)));
    if d < best, best = d; lg = l; end
  end
end

function w = fig_width_cm()
  % width of every figure on the A4 page, cm. Insert the PNG in Word at this width (100 %).
  w = 17;
end
