% Section 3.6.2: accuracy expected from the Simulink model before the measurements
% (1 x 1 m grid, 25 points, signals A and D, method M6)
clear; close all
cd(fileparts(mfilename('fullpath')));   % work in the folder of this script (model files and saved results)
ENGINE = 'simulink';      % 'simulink' = records from the .slx model, 'matlab' = same model as code (faster)
OBST_ENGINE = ENGINE;     % engine for the wall and blocked-beacon records (made once, then saved);
                          % 'matlab' = the same model as code, much faster (Appendix 5: same signals)
nMC    = 30;              % Monte Carlo runs for the error budget and the error map
nMC2   = 10;              % Monte Carlo runs for the noise and obstacle tests
REDO   = false;           % false: if the results are saved, only draw the figures (a few seconds)
                          % true:  run the Monte Carlo again (needed after changing a setting above)
rng(3);
outDir = 'results_sim_vs_real'; if ~exist(outDir, 'dir'), mkdir(outDir); end

% ---------------- hardware settings (same as sim_vs_real.m) ----------------
P = ips_default_params();
P.Q_tx = 65;                          % -10 dB width of signal A = 1.46 kHz
fs = 500e3; Nrec = 4000; temp = 22; c = 331.3 + 0.606*temp;
nBurst = 20; nCal = 50;               % bursts per point and at the calibration point
ampA_cal = 121;                       % peak of signal A, beacon 1, grid centre (counts)
LAB.B = [0 0; 1 0; 0 1; 1 1]; LAB.z = 1.037;
[gx, gy] = meshgrid(0:0.25:1); LAB.pts = [gx(:) gy(:)]; LAB.P0 = [0.5 0.5];
LAB.noise = 2.3;                      % ADC noise std (counts)
LAB.gain  = [127 139 35 157]/127;     % relative beacon gains

% ---------------- tolerances of the setup ----------------
sT = P.temp_err_std;      % error of the air temperature used for the speed of sound (0.5 degC)
sB = P.survey_err_std;    % error of the beacon x-y positions (2 mm)
sH = 5e-3;                % error of each beacon height, measured with a tape (5 mm)
sP = 1e-3;                % placement of the transmitter on a grid mark (1 mm)
steps = {'noise', '+ temp.', '+ beacon x-y', '+ height', '+ placement'};

% ---------------- obstacle cases ----------------
% wall: reflecting wall parallel to the y axis, 0.15 m outside the grid (x = 1.15 m), reflection 0.9
% blocked: direct path of beacon 2 is 20 dB weaker (an object between the beacon and the transmitter)
P.refl_axis = 'x'; P.refl_pos = 1.15; P.refl_gamma = 0.9;
P.block_beacon = 2; P.block_att = 0.1;
cases  = {'free', 'wall', 'block', 'blockwall'};
caseLb = {'free space', 'wall 0.15 m from the grid', 'beacon 2 blocked (-20 dB)', 'beacon 2 blocked + wall'};
nzl = [2.3 5 10 20 40 80];            % noise levels for the noise test (counts std)

% ---------------- received signals from the Simulink model (noise-free) ----------------
P.fs_adc = fs; P.engine = ENGINE; P.refl_on = false; P.block_on = false;
if strcmpi(ENGINE, 'simulink')
    mdl = 'ips_ultrasound_model';
    if ~bdIsLoaded(mdl)
        if exist([mdl '.slx'], 'file'), load_system(mdl); else, build_ips_model(); end
    end
    set_param(mdl, 'FastRestart', 'off');
    P.fsim = 1e6;  P.maxDelay = round(30e-3*P.fsim);
end
F = ips_filters(P);
sigs = {'A', 'burst'; 'D', 'mseq'};
cacheVR = fullfile(outDir, ['model_records_' ENGINE '_nominal_nominal.mat']);   % made by sim_vs_real.m
cacheOb = fullfile(outDir, ['model_records_' OBST_ENGINE '_obstacles.mat']);
COs = struct();                                       % saved records (filled one case at a time)
if isfile(cacheOb)
    q = load(cacheOb);
    if isfield(q, 'COs'), COs = q.COs; elseif isfield(q, 'CO'), COs = q.CO; end
end
if isfile(cacheVR)
    q = load(cacheVR, 'CL'); CO.free = q.CL.LAB;
elseif isfield(COs, 'free')
    CO.free = COs.free;
else
    fprintf('Running the model (%s), free space ...\n', ENGINE);
    for s = 1:2, CO.free.(sigs{s,1}) = model_records(LAB, sigs{s,2}, P, F, Nrec); end
    COs.free = CO.free; save(cacheOb, 'COs');
end
for k = 2:4
    for s = 1:2
        if isfield(COs, cases{k}) && isfield(COs.(cases{k}), sigs{s,1}), continue; end
        fprintf('Running the model (%s), %s, signal %s ', OBST_ENGINE, caseLb{k}, sigs{s,1}); tic
        Pk = P; Pk.engine = OBST_ENGINE; Pk.refl_on = any(k == [2 4]); Pk.block_on = any(k == [3 4]);
        COs.(cases{k}).(sigs{s,1}) = model_records(LAB, sigs{s,2}, Pk, F, Nrec);
        save(cacheOb, 'COs');                         % saved after every case: a stop loses only this one
        fprintf('   %.0f s\n', toc);
    end
    CO.(cases{k}) = COs.(cases{k});
end
Pa = P; Pa.fsim = fs; Fa = ips_filters(Pa);
gNoise = 1/sqrt(Fa.noise_gain);
iC = find(all(abs(LAB.pts - LAB.P0) < 1e-9, 2));
K = ampA_cal / max(abs(CO.free.A.pts(:,1,iC)));

nP = size(LAB.pts, 1); nS = numel(steps);
D0  = zeros(nP, 4); for b = 1:4, D0(:,b) = dist3(LAB.B(b,:), LAB.pts, LAB.z); end
Dc0 = dist3(LAB.B, LAB.P0, LAB.z)';

resFile = fullfile(outDir, ['sim_predicted_accuracy_' ENGINE '.mat']);
if ~REDO && isfile(resFile)
    load(resFile, 'Yb', 'P95', 'mapA', 'mapD', 'Yn', 'OKn', 'Yo', 'Mo', 'Bo', 'nMC', 'nMC2');
    fprintf('Results loaded from %s (set REDO = true to run the Monte Carlo again)\n', resFile);
else
tic
% ================= 1) error budget: tolerances added one after another =================
E = nan(nP, nS, 2, nMC);              % position error of every point (m)
fprintf('Error budget ');
for m = 1:nMC
    for s = 1:2
        C = CO.free.(sigs{s,1});
        R = simulate_setup(LAB, C, C, K, nBurst, nCal, gNoise, Fa, fs);
        T = R.T;  Tc = R.Tcal;
        E(:,1,s,m) = pt_errors(T, Tc, LAB, c);
        % speed of sound: the real air temperature differs from the measured one
        c1 = 331.3 + 0.606*(temp + sT*randn);
        T  = T  + D0*(1/c1 - 1/c);
        Tc = Tc + Dc0*(1/c1 - 1/c);
        E(:,2,s,m) = pt_errors(T, Tc, LAB, c);
        % beacon x-y: the real beacons are not exactly at the corners
        Bt = LAB.B + sB*randn(4, 2);
        for b = 1:4
            T(:,b) = T(:,b) + (dist3(Bt(b,:), LAB.pts, LAB.z) - D0(:,b))/c;
            Tc(b)  = Tc(b)  + (dist3(Bt(b,:), LAB.P0, LAB.z) - Dc0(b))/c;
        end
        E(:,3,s,m) = pt_errors(T, Tc, LAB, c);
        % beacon heights
        zt = LAB.z + sH*randn(1, 4);
        for b = 1:4
            T(:,b) = T(:,b) + (dist3(Bt(b,:), LAB.pts, zt(b)) - dist3(Bt(b,:), LAB.pts, LAB.z))/c;
            Tc(b)  = Tc(b)  + (dist3(Bt(b,:), LAB.P0, zt(b)) - dist3(Bt(b,:), LAB.P0, LAB.z))/c;
        end
        E(:,4,s,m) = pt_errors(T, Tc, LAB, c);
        % transmitter placement on the grid marks and on the calibration mark
        Pt = LAB.pts + sP*randn(nP, 2);  P0t = LAB.P0 + sP*randn(1, 2);
        for b = 1:4
            T(:,b) = T(:,b) + (dist3(Bt(b,:), Pt, zt(b)) - dist3(Bt(b,:), LAB.pts, zt(b)))/c;
            Tc(b)  = Tc(b)  + (dist3(Bt(b,:), P0t, zt(b)) - dist3(Bt(b,:), LAB.P0, zt(b)))/c;
        end
        E(:,5,s,m) = pt_errors(T, Tc, LAB, c);
    end
    fprintf('.');
end
fprintf('\n');
Yb = zeros(nS, 2); P95 = Yb;
for k = 1:nS
    for s = 1:2
        e = squeeze(E(:,k,s,:)); e = e(~isnan(e));
        Yb(k,s) = 1e3*sqrt(mean(e.^2));  P95(k,s) = 1e3*prctile_(e, 95);
    end
end
mapA = 1e3*sqrt(mean(squeeze(E(:,nS,1,:)).^2, 2));    % RMSE of every point, all tolerances
mapD = 1e3*sqrt(mean(squeeze(E(:,nS,2,:)).^2, 2));

% ================= 2) noise test: free space, no tolerances =================
Yn = zeros(numel(nzl), 2); OKn = Yn;
fprintf('Noise test ');
for q = 1:numel(nzl)
    S2 = LAB; S2.noise = nzl(q);
    for s = 1:2
        C = CO.free.(sigs{s,1}); e = [];
        for m = 1:nMC2
            R = simulate_setup(S2, C, C, K, nBurst, nCal, gNoise, Fa, fs);
            e = [e; pt_errors(R.T, R.Tcal, LAB, c)];
        end
        Yn(q,s) = 1e3*sqrt(mean(e(~isnan(e)).^2));  OKn(q,s) = 100*mean(~isnan(e));
    end
    fprintf('.');
end
fprintf('\n');

% ================= 3) obstacles: calibration in free space, then the obstacle is added =================
Yo = zeros(numel(cases), 2); Mo = Yo; Bo = Yo;
fprintf('Obstacle test ');
for k = 1:numel(cases)
    for s = 1:2
        sg = sigs{s,1}; e = []; nb = [];
        for m = 1:nMC2
            R = simulate_setup(LAB, CO.(cases{k}).(sg), CO.free.(sg), K, nBurst, nCal, gNoise, Fa, fs);
            e = [e; pt_errors(R.T, R.Tcal, LAB, c)];  nb = [nb; sum(~isnan(R.T), 2)];
        end
        Yo(k,s) = 1e3*sqrt(mean(e(~isnan(e)).^2));  Mo(k,s) = 1e3*max(e);  Bo(k,s) = mean(nb);
    end
    fprintf('.');
end
fprintf('\n');

save(resFile, 'Yb', 'P95', 'mapA', 'mapD', 'Yn', 'OKn', 'Yo', 'Mo', 'Bo', 'nMC', 'nMC2');
fprintf('Monte Carlo time %.0f s, results saved in %s\n', toc, resFile);
end

% ---------------- results ----------------
fprintf('\n1) Error budget, 1 x 1 m grid (%d runs): RMSE / 95 %% error (mm)\n', nMC);
fprintf('%-16s %16s %16s\n', 'step', 'signal A', 'signal D');
for k = 1:nS, fprintf('%-16s %8.1f / %5.1f %8.1f / %5.1f\n', steps{k}, Yb(k,1), P95(k,1), Yb(k,2), P95(k,2)); end
fprintf('   tolerances: temperature %.1f degC, beacon x-y %.0f mm, height %.0f mm, placement %.0f mm\n', ...
        sT, 1e3*sB, 1e3*sH, 1e3*sP);
fprintf('   all tolerances: centre %.1f / %.1f mm, largest point %.1f / %.1f mm (A / D)\n', ...
        mapA(iC), mapD(iC), max(mapA), max(mapD));
fprintf('\n2) Noise test (no tolerances, %d runs)\n', nMC2);
fprintf('%-14s %10s %8s %10s %8s\n', 'noise (counts)', 'RMSE A', 'points', 'RMSE D', 'points');
for q = 1:numel(nzl), fprintf('%-14.1f %7.1f mm %6.0f %% %7.1f mm %6.0f %%\n', nzl(q), Yn(q,1), OKn(q,1), Yn(q,2), OKn(q,2)); end
fprintf('\n3) Obstacles (no tolerances, %d runs)\n', nMC2);
fprintf('%-28s %10s %10s %10s %10s %8s %8s\n', 'case', 'RMSE A', 'max A', 'RMSE D', 'max D', 'beac. A', 'beac. D');
for k = 1:numel(cases)
    fprintf('%-28s %7.1f mm %7.1f mm %7.1f mm %7.1f mm %8.2f %8.2f\n', caseLb{k}, Yo(k,1), Mo(k,1), Yo(k,2), Mo(k,2), Bo(k,1), Bo(k,2));
end

fid = fopen(fullfile(outDir, 'sim_predicted_accuracy.csv'), 'w');
fprintf(fid, 'error budget,RMSE_A_mm,P95_A_mm,RMSE_D_mm,P95_D_mm\n');
for k = 1:nS, fprintf(fid, '%s,%.2f,%.2f,%.2f,%.2f\n', steps{k}, Yb(k,1), P95(k,1), Yb(k,2), P95(k,2)); end
fprintf(fid, '\nnoise_counts,RMSE_A_mm,points_A_pct,RMSE_D_mm,points_D_pct\n');
for q = 1:numel(nzl), fprintf(fid, '%.1f,%.2f,%.0f,%.2f,%.0f\n', nzl(q), Yn(q,1), OKn(q,1), Yn(q,2), OKn(q,2)); end
fprintf(fid, '\nobstacle,RMSE_A_mm,max_A_mm,RMSE_D_mm,max_D_mm,beacons_A,beacons_D\n');
for k = 1:numel(cases), fprintf(fid, '%s,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f\n', caseLb{k}, Yo(k,1), Mo(k,1), Yo(k,2), Mo(k,2), Bo(k,1), Bo(k,2)); end
fprintf(fid, '\npoint_x_m,point_y_m,RMSE_A_mm,RMSE_D_mm\n');
for i = 1:nP, fprintf(fid, '%.2f,%.2f,%.2f,%.2f\n', LAB.pts(i,1), LAB.pts(i,2), mapA(i), mapD(i)); end
fclose(fid);

cA = [0.00 0.40 0.90]; cD = [0.78 0.00 0.60]; cols = [cA; cD];

% ================= figure 1: error budget =================
f1 = figure('Color', 'w', 'Position', [80 80 900 430]);
hb = bar(Yb, 'BarWidth', 0.8); hold on; grid on; box on
set(hb(1), 'FaceColor', cA); set(hb(2), 'FaceColor', cD);
xlim([0.4 nS + 0.6]); ylim([0 1.25*max(Yb(:))]);
set(gca, 'XTick', 1:nS, 'XTickLabel', steps);
ylabel('Position RMSE (mm)');
title('Error budget: setup tolerances added one after another', 'FontWeight', 'normal');
legend({'signal A (burst)', 'signal D (m-sequence)'}, 'Location', 'northwest');
for k = 1:nS
    for s = 1:2
        text(k + (s - 1.5)*0.32, Yb(k,s), sprintf('%.1f', Yb(k,s)), 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'bottom', 'Tag', 'barLabel', 'FontSize', 10);
    end
end
save_big(f1, fullfile(outDir, 'fig_sim_budget.png'));

% ================= figure 2: error of every grid point (all tolerances) =================
cm = ylgnbu(64);
f2 = figure('Color', 'w', 'Position', [80 80 900 430]);
cmax = ceil(max([mapA; mapD]));
maps = {mapA, mapD}; ttl = {'(a) Signal A', '(b) Signal D'};
px = [0.07 0.48]; ax = zeros(1, 2);
for s = 1:2
    ax(s) = axes('Position', [px(s) 0.16 0.36 0.74]);
    M = reshape(maps{s}, 5, 5);                 % rows = y, columns = x
    imagesc(0:0.25:1, 0:0.25:1, M, [0 cmax]); axis xy equal; hold on
    colormap(cm);
    xlim([-0.125 1.125]); ylim([-0.125 1.125]);
    set(gca, 'XTick', 0:0.25:1, 'YTick', 0:0.25:1);
    for i = 1:nP
        v = maps{s}(i);
        tc = [0 0 0]; if v > 0.55*cmax, tc = [1 1 1]; end
        isB = find(all(abs(LAB.B - LAB.pts(i,:)) < 1e-9, 2));
        if isempty(isB)
            text(LAB.pts(i,1), LAB.pts(i,2), sprintf('%.1f', v), 'HorizontalAlignment', 'center', ...
                 'Color', tc, 'Tag', 'barLabel', 'FontSize', 9);
        else
            rectangle('Position', [LAB.pts(i,:) - 0.115, 0.23, 0.23], 'EdgeColor', 'k', 'LineWidth', 1.5);
            text(LAB.pts(i,1), LAB.pts(i,2) + 0.06, sprintf('B%d', isB), 'HorizontalAlignment', 'center', ...
                 'Color', tc, 'Tag', 'barLabel', 'FontSize', 8, 'FontWeight', 'bold');
            text(LAB.pts(i,1), LAB.pts(i,2) - 0.04, sprintf('%.1f', v), 'HorizontalAlignment', 'center', ...
                 'Color', tc, 'Tag', 'barLabel', 'FontSize', 9);
        end
    end
    xlabel('x (m)');
    if s == 1, ylabel('y (m)'); else, set(gca, 'YTickLabel', {}); end
    title(sprintf('%s, RMSE %.1f mm', ttl{s}, Yb(nS,s)), 'FontWeight', 'normal');
end
cb = colorbar(ax(2), 'EastOutside');
set(ax(2), 'Position', [px(2) 0.16 0.36 0.74]);
set(cb, 'Position', [0.87 0.16 0.025 0.74]);
ylabel(cb, 'RMSE (mm)');
save_big(f2, fullfile(outDir, 'fig_sim_error_map.png'));

% ================= figure 3: noise test =================
f3 = figure('Color', 'w', 'Position', [80 80 900 400]);
loglog(nzl, Yn(:,1), '-o', 'Color', cA, 'LineWidth', 1.5); hold on; grid on; box on
loglog(nzl, Yn(:,2), '-s', 'Color', cD, 'LineWidth', 1.5);
yl = [0.5 2*max(Yn(:))];
plot([2.3 2.3], yl, 'k--', 'LineWidth', 1.2, 'HandleVisibility', 'off');
text(2.45, yl(2)/1.5, 'noise of the hardware', 'HorizontalAlignment', 'left', 'Tag', 'barLabel', 'FontSize', 10);
for q = 1:numel(nzl)
    for s = 1:2
        if OKn(q,s) < 99.5 && ~isnan(Yn(q,s))
            text(nzl(q)*1.08, Yn(q,s)*(1 + 0.25*(1.5 - s)*2), sprintf('%.0f %%', OKn(q,s)), 'Color', cols(s,:), ...
                 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'Tag', 'barLabel', 'FontSize', 9);
        end
    end
end
xlim([2 120]); ylim(yl);
yt = [0.5 1 2 5 10 20 50 100]; yt = yt(yt >= yl(1) & yt <= yl(2));
set(gca, 'XTick', nzl, 'XTickLabel', arrayfun(@(v) sprintf('%g', v), nzl, 'UniformOutput', false), ...
         'YTick', yt, 'YTickLabel', arrayfun(@(v) sprintf('%g', v), yt, 'UniformOutput', false));
xlabel('ADC noise std (counts)'); ylabel('Position RMSE (mm)');
title('Position error when the noise grows', 'FontWeight', 'normal');
legend({'signal A (burst)', 'signal D (m-sequence)'}, 'Location', 'southeast');
save_big(f3, fullfile(outDir, 'fig_sim_noise_test.png'));

% ================= figure 4: obstacles =================
f4 = figure('Color', 'w', 'Position', [80 80 900 400]);
xl = [0.5 10^ceil(log10(2*max(Yo(:))))];
hb = barh(Yo, 'BarWidth', 0.8); hold on; grid on; box on
set(hb(1), 'FaceColor', cA); set(hb(2), 'FaceColor', cD);
set(hb, 'BaseValue', xl(1));
set(gca, 'YTick', 1:numel(cases), 'YTickLabel', caseLb, 'YDir', 'reverse', 'XScale', 'log');
xlim(xl); ylim([0.4 numel(cases) + 0.6]);
xt = [1 10 100 1000]; xt = xt(xt <= xl(2));
set(gca, 'XTick', xt, 'XTickLabel', arrayfun(@(v) sprintf('%g', v), xt, 'UniformOutput', false));
xlabel('Position RMSE (mm)');
title('Wall and blocked beacon', 'FontWeight', 'normal');
legend({'signal A (burst)', 'signal D (m-sequence)'}, 'Location', 'northeast');
for k = 1:numel(cases)
    for s = 1:2
        text(Yo(k,s)*1.1, k + (s - 1.5)*0.32, sprintf('%.1f', Yo(k,s)), 'HorizontalAlignment', 'left', ...
             'VerticalAlignment', 'middle', 'Tag', 'barLabel', 'FontSize', 10);
    end
end
save_big(f4, fullfile(outDir, 'fig_sim_obstacles.png'));
fprintf('\nSaved fig_sim_budget.png, fig_sim_error_map.png, fig_sim_noise_test.png, fig_sim_obstacles.png\n');


% =========================== functions ===========================
function e = pt_errors(T, Tc, S, c)
% position error of every point (m) with the centre calibration
  off = Tc - dist3(S.B, S.P0, S.z)'/c;
  e = nan(size(S.pts,1), 1);
  for i = 1:size(S.pts,1)
    ok = ~isnan(T(i,:)) & ~isnan(off);
    if sum(ok) < 3, continue; end
    p = trilat(S.B(ok,:), S.z, c*(T(i,ok) - off(ok))', S.P0);
    e(i) = norm(p - S.pts(i,:));
  end
end

function v = prctile_(x, p)
  x = sort(x(:)); n = numel(x);
  v = interp1((0:n-1)/(n-1)*100, x, p);
end

function cm = ylgnbu(n)
  a = [255 255 217; 199 233 180; 127 205 187; 65 182 196; 29 145 192; 34 94 168; 12 44 132]/255;
  cm = interp1(linspace(0, 1, size(a,1)), a, linspace(0, 1, n));
end

function d = dist3(B, p, z)
  d = sqrt(sum((B - p).^2, 2) + z.^2);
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

function R = simulate_setup(S, C, Ccal, K, nBurst, nCal, gN, Fa, fs)
% arrivals (median of the bursts): test points from C, calibration point from Ccal
  nP = size(S.pts,1); R.T = nan(nP,4); R.Tcal = nan(1,4);
  for b = 1:4
    g = K*S.gain(b);
    R.Tcal(b) = med_arrival(g*Ccal.cal(:,b), nCal, S.noise, gN, Fa, fs);
    for i = 1:nP
      R.T(i,b) = med_arrival(g*C.pts(:,b,i), nBurst, S.noise, gN, Fa, fs);
    end
  end
end

function T = med_arrival(clean, nB, sig, gN, Fa, fs)
% median arrival of nB bursts with filtered noise (all bursts in one matrix)
  n  = numel(clean);
  nz = sig*gN*filter(Fa.bB, Fa.aB, randn(n+400, nB)); nz = nz(401:end, :);
  X  = min(max(round(2048 + clean(:) + nz), 0), 4095);
  t  = arr_m6(X, fs);
  ok = ~isnan(t);
  if sum(ok) >= nB/2, T = median(t(ok)); else, T = NaN; end
end

function t = arr_m6(X, fs)
% M6: 40 kHz matched filter + first arrival, for every column of X (one burst per column).
% Same result as sim_vs_real.m; the matched filter is done with the FFT, which is much faster.
  X = double(X); [n, nb] = size(X); L = round(0.6e-3*fs); m = (0:L-1)';
  tp = sin(2*pi*40e3*m/fs) .* (0.5 - 0.5*cos(2*pi*m/(L-1))); tp = tp/norm(tp);
  h = zeros(n,1); h(1) = 1; h(2:n/2) = 2; h(n/2+1) = 1;
  i1 = round(0.4e-3*fs); i2 = round(2.0e-3*fs);
  Y = X - mean(X(i1:i2,:), 1);
  nf = 2^nextpow2(n + L);
  Z = ifft(fft(Y, nf) .* fft(flipud(tp), nf));              % = filter(flipud(tp), 1, Y)
  env = abs(ifft(fft(real(Z(1:n,:))) .* h));
  t = nan(1, nb);
  for c = 1:nb, t(c) = first_arrival(env(:,c), fs, i1, i2, L); end
end

function t = first_arrival(env, fs, i1, i2, L)
  n = numel(env);
  nzw = env(i1+L:i2); thr = mean(nzw) + 8*std(nzw);
  t = NaN; j = i2;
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

% ---------------- save the figure 17 cm wide with big text (same as the other scripts) ----------------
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
