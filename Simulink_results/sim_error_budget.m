% Sections 3.6.2 and 4.11: error budget - simulated position error in the 1 x 1 m grid when the
% measured error sources are added one after another (signals A and D, method M6)
clear; close all
cd(fileparts(mfilename('fullpath')));   % work in the folder of this script (model files and saved results)
ENGINE = 'simulink';      % same records as sim_vs_real.m ('matlab' = same model as code, faster)
nMC    = 30;              % Monte Carlo runs (new noise and new random errors in every run)
rng(2);
outDir = 'results_sim_vs_real'; if ~exist(outDir, 'dir'), mkdir(outDir); end

% ---------------- hardware and measurement settings (same as sim_vs_real.m) ----------------
P = ips_default_params();
P.Q_tx = 65;                          % -10 dB width of signal A = measured 1.46 kHz
fs = 500e3; Nrec = 4000; temp = 22; c = 331.3 + 0.606*temp;
nBurst = 20; nCal = 50;
ampA_cal = 121;                       % measured peak of signal A, beacon 1, grid centre (counts)
LAB.B = [0 0; 1 0; 0 1; 1 1]; LAB.z = 1.037;
[gx, gy] = meshgrid(0:0.25:1); LAB.pts = [gx(:) gy(:)]; LAB.P0 = [0.5 0.5];
LAB.noise = 2.3;                      % measured noise std (counts)
LAB.gain  = [127 139 35 157]/127;     % measured relative beacon gains

% ---------------- error sources: value and where it comes from ----------------
dT     = 0.5;      % temperature change during a session, degC (+-, thermometer resolution)
sPlace = 1e-3;     % transmitter placement on a grid mark, m (measured repeatability < 1 mm)
sH     = 5e-3;     % beacon height error, m (height measured with a tape)
% measured ranging error of each beacon after the centre calibration, M6, S4:
%            bias (mm)  std (mm)
RNG.A = [   -1.36      3.51;     % SIG1
             6.15      4.38;     % SIG2
             3.45      3.74;     % SIG3
            -0.57      3.24];    % SIG4
RNG.D = [   -1.54      2.53;
             4.34      3.39;
             1.26      2.99;
            -0.16      2.83];
MEAS = struct('A', 7.5, 'D', 5.9);    % measured position RMSE, S4, M6

% bars 1-4 add the modelled sources one after another, bar 5 uses the measured ranging error
% (it already contains the real placement, height and temperature errors, so it is not added on top)
steps = {'noise', '+ temp.', '+ placement', '+ height', 'meas. ranging'};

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
cacheEB = fullfile(outDir, ['model_records_' ENGINE '_lab.mat']);
if isfile(cacheVR)
    q = load(cacheVR, 'CL'); CL = q.CL;
elseif isfile(cacheEB)
    q = load(cacheEB, 'CL'); CL = q.CL;
else
    fprintf('Running the model (%s) for every grid point ...\n', ENGINE);
    for s = 1:2, CL.LAB.(sigs{s,1}) = model_records(LAB, sigs{s,2}, P, F, Nrec); end
    save(cacheEB, 'CL');
end
Pa = P; Pa.fsim = fs; Fa = ips_filters(Pa);
gNoise = 1/sqrt(Fa.noise_gain);
iC = find(all(abs(LAB.pts - LAB.P0) < 1e-9, 2));
K = ampA_cal / max(abs(CL.LAB.A.pts(:,1,iC)));

% ---------------- Monte Carlo ----------------
nP = size(LAB.pts, 1);
D0 = zeros(nP, 4);                                    % true distances
for b = 1:4, D0(:,b) = dist3(LAB.B(b,:), LAB.pts, LAB.z); end
Dc0 = dist3(LAB.B, LAB.P0, LAB.z)';                   % distances from the calibration point
rmse = zeros(nMC, numel(steps), 2);
for m = 1:nMC
    for s = 1:2
        sg = sigs{s,1};
        R = simulate_setup(LAB, CL.LAB.(sg), K, nBurst, nCal, gNoise, Fa, fs);   % new noise
        T = R.T;  Tc = R.Tcal;
        T0 = T;  Tc0 = Tc;
        % 1) ADC noise only
        rmse(m,1,s) = rms_err(T, Tc, LAB, c);
        % 2) temperature: the speed of sound changes after the calibration
        c1 = 331.3 + 0.606*(temp + dT*(2*rand - 1));
        T = T + D0*(1/c1 - 1/c);
        rmse(m,2,s) = rms_err(T, Tc, LAB, c);
        % 3) transmitter placement: the tag is a little off each grid mark
        Pt = LAB.pts + sPlace*randn(nP, 2);
        for b = 1:4, T(:,b) = T(:,b) + (dist3(LAB.B(b,:), Pt, LAB.z) - D0(:,b))/c; end
        rmse(m,3,s) = rms_err(T, Tc, LAB, c);
        % 4) beacon heights: each real height differs from the 1.037 m used in the processing
        zb = LAB.z + sH*randn(1, 4);
        for b = 1:4
            T(:,b) = T(:,b) + (dist3(LAB.B(b,:), Pt, zb(b)) - dist3(LAB.B(b,:), Pt, LAB.z))/c;
            Tc(b)  = Tc(b)  + (dist3(LAB.B(b,:), LAB.P0, zb(b)) - Dc0(b))/c;
        end
        rmse(m,4,s) = rms_err(T, Tc, LAB, c);
        % 5) ADC noise + measured ranging error of each beacon after the calibration
        E = RNG.(sg); T = T0;
        for b = 1:4, T(:,b) = T(:,b) + (E(b,1) + E(b,2)*randn(nP,1))/1e3/c; end
        rmse(m,5,s) = rms_err(T, Tc0, LAB, c);
    end
    fprintf('.');
end
fprintf('\n');
Y = 1e3*squeeze(median(rmse, 1));                     % steps x signals, mm

% ---------------- results ----------------
fprintf('\nError budget, 1 x 1 m grid, 25 points, M6 (median of %d runs), RMSE in mm\n', nMC);
fprintf('%-28s %8s %8s\n', 'step', 'A', 'D');
for k = 1:numel(steps)
    fprintf('%-28s %8.1f %8.1f\n', steps{k}, Y(k,1), Y(k,2));
end
fprintf('%-28s %8.1f %8.1f\n', 'measured (S4)', MEAS.A, MEAS.D);
fid = fopen(fullfile(outDir, 'error_budget.csv'), 'w');
fprintf(fid, 'step,RMSE_A_mm,RMSE_D_mm\n');
for k = 1:numel(steps), fprintf(fid, '%s,%.2f,%.2f\n', steps{k}, Y(k,1), Y(k,2)); end
fprintf(fid, 'measured S4,%.2f,%.2f\n', MEAS.A, MEAS.D);
fclose(fid);

% ---------------- figure ----------------
f = figure('Color', 'w', 'Position', [80 80 900 460]);
b = bar(Y, 'BarWidth', 0.8); hold on; grid on; box on
set(b(1), 'FaceColor', [0.00 0.40 0.90]); set(b(2), 'FaceColor', [0.78 0.00 0.60]);
xl = [0.4 numel(steps) + 0.6];
plot(xl, [1 1]*MEAS.A, '--', 'Color', [0.00 0.40 0.90], 'LineWidth', 1.5);
plot(xl, [1 1]*MEAS.D, '--', 'Color', [0.78 0.00 0.60], 'LineWidth', 1.5);
yl = [0 1.2*max([Y(:); MEAS.A])];
plot([4.5 4.5], yl, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2, 'HandleVisibility', 'off');
xlim(xl); ylim(yl);
set(gca, 'XTick', 1:numel(steps), 'XTickLabel', steps);
ylabel('Position RMSE (mm)');
lg = legend({'simulated, signal A', 'simulated, signal D', 'measured, signal A', 'measured, signal D'}, ...
            'Location', 'northoutside', 'Orientation', 'horizontal');
try, set(lg, 'NumColumns', 2); catch, end
for k = 1:numel(steps)
    for s = 1:2
        x = k + (s - 1.5)*0.4*0.8;
        text(x, Y(k,s), sprintf('%.1f', Y(k,s)), 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'bottom', 'Tag', 'barLabel', 'FontSize', 10);
    end
end
save_big(f, fullfile(outDir, 'fig_sim_error_budget.png'));
fprintf('Saved %s\n', fullfile(outDir, 'fig_sim_error_budget.png'));


% =========================== functions ===========================
function v = rms_err(T, Tc, S, c)
% position RMSE (m) with the centre calibration and the geometry used in the processing
  off = Tc - dist3(S.B, S.P0, S.z)'/c;
  e = nan(size(S.pts,1), 1);
  for i = 1:size(S.pts,1)
    ok = ~isnan(T(i,:)) & ~isnan(off);
    if sum(ok) < 3, continue; end
    p = trilat(S.B(ok,:), S.z, c*(T(i,ok) - off(ok))', S.P0);
    e(i) = norm(p - S.pts(i,:));
  end
  e = e(~isnan(e)); v = sqrt(mean(e.^2));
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

function R = simulate_setup(S, C, K, nBurst, nCal, gN, Fa, fs)
% arrivals (median of the bursts) at the calibration point and at every grid point
  nP = size(S.pts,1); R.T = nan(nP,4); R.Tcal = nan(1,4);
  for b = 1:4
    g = K*S.gain(b);
    R.Tcal(b) = med_arrival(g*C.cal(:,b), nCal, S.noise, gN, Fa, fs);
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
