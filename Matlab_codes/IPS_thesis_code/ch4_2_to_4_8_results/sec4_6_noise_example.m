% Section 4.6.3: effect of noise on one real received burst (S4, signal A, grid centre, beacon B1)
% white noise is added to the recorded burst, as in the noise test (Table 4.18); the envelope
% method M4 and the matched filter M6 are the same functions as in sec4_2_to_4_8_make_results.m
clear; close all
folder = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'ips_data', 'sec4_2_S4_grid_ABCD_20261126');   % S4 session folder
capFile = 'S4_sigA_x050_y050.mat';    % transmitter at the grid centre (0.5, 0.5)
calFile = 'S4_sigA_calib_r3.mat';     % calibration used by make_results (the last one)
beacon  = 1;                          % beacon shown
burst   = 1;                          % burst shown
noiseLv = [0 20 80];                  % added white noise (ADC counts RMS), as in Table 4.18
fs = 500e3; durA = 0.375e-3;
rng(1);
outDir = fullfile(folder, '..', 'results_ch4'); if ~exist(outDir, 'dir'), mkdir(outDir); end

C = load(fullfile(folder, calFile), 'raw');
T = make_templates(C.raw, fs, durA);              % measured pulse of every beacon = matched filter template
q = load(fullfile(folder, capFile), 'raw');
x = double(q.raw(:, burst, beacon)); n = numel(x);
t = (0:n-1)'/fs*1e3;                               % ms

f = figure('Color', 'w', 'Position', [80 80 900 540]);
for k = 1:numel(noiseLv)
    y = x + noiseLv(k)*randn(n, 1);
    [t4, pk, nz] = env_time(y, fs);                % M4: envelope, 30 % of the maximum (8 x noise needed)
    L6 = mf_first(y, T.tpl{beacon}, T.a(beacon), durA, fs);   % M6: matched filter + first arrival
    [~, pk0, nz0] = env_time(x, fs);
    snr = 20*log10(pk0/sqrt(nz0^2 + noiseLv(k)^2));
    yb = y - mean(y(300:1000));
    subplot(numel(noiseLv), 1, k); hold on; grid on; box on
    plot(t, yb, '-', 'Color', [0.45 0.45 0.45], 'LineWidth', 0.6);
    yl = 330;
    h6 = plot(NaN, NaN, 'b-', 'LineWidth', 2.2); h4 = plot(NaN, NaN, 'r--', 'LineWidth', 2.2);   % M4 on top (often the same time)
    if ~isnan(t4), set(h4, 'XData', 1e3*t4*[1 1], 'YData', [-yl yl]); m4 = 'found'; else, m4 = 'not found'; end
    if ~isnan(L6), set(h6, 'XData', (L6 - 1)/fs*1e3*[1 1], 'YData', [-yl yl]); m6 = 'found'; else, m6 = 'not found'; end
    xlim([0 8]); ylim([-yl yl]); ylabel('ADC (counts)'); set(gca, 'YTick', [-200 0 200]);
    if k == numel(noiseLv), xlabel('time after the transmit trigger (ms)'); end
    if noiseLv(k) == 0, nm = 'No added noise'; else, nm = sprintf('Added noise %d counts', noiseLv(k)); end
    title(sprintf('(%c) %s, SNR %.0f dB: M4 %s, M6 %s', 'a' + k - 1, nm, snr, m4, m6), 'FontWeight', 'normal');
    if k == 1
        legend([h4 h6], {'M4 envelope, arrival', 'M6 matched filter, arrival'}, 'Location', 'northwest');
    end
    fprintf('noise %3d counts: SNR %5.1f dB, M4 %s, M6 %s\n', noiseLv(k), snr, m4, m6);
end
save_big(f, fullfile(outDir, 'fig_noise_example_S4.png'));
fprintf('Saved %s\n', fullfile(outDir, 'fig_noise_example_S4.png'));


% =========================== functions (same as sec4_2_to_4_8_make_results.m) ===========================
function T = make_templates(raw, fs, dur)
  [n, N, nb] = size(raw);
  for b = 1:nb
    Y = double(squeeze(raw(:,:,b)));  w = mean(Y - mean(Y(300:1000,:),1), 2);
    tt = env_time(w, fs);
    if isnan(tt), j = 1500; else, j = round(tt*fs); end
    s0 = max(301, j - round(0.1e-3*fs));  e0 = min(n, j + round((dur + 0.6e-3)*fs));
    seg = w(s0:e0);  M = numel(seg);  m = round(0.1*M);
    tap = ones(M,1); r = 0.5 - 0.5*cos(pi*(0:m-1)'/m); tap(1:m) = r; tap(end-m+1:end) = flipud(r);
    T.tpl{b} = seg .* tap;  T.s0(b) = s0;  T.a(b) = j - s0;  T.tref(b) = tt;  T.dur = dur;
  end
end


function L = mf_first(y, tpl, a, dur, fs)
  % M6: the matched filter finds the pulse, the first arrival is measured in a window around it.
  % Returns the 1-based arrival index (fractional) or NaN if no pulse is detected.
  n = numel(y); M = numel(tpl); nfft = 8192;
  y = y - mean(y(300:1000)); sy = std(y(300:1000)); sn = sy*norm(tpl);   % noise level of the filter output
  r = real(ifft(fft(y,nfft) .* conj(fft(tpl,nfft))));
  e = abs(ifft(fft(r).*hilb(nfft)));
  lo = 300; hi = n - M + 1;
  if hi <= lo + 2, L = NaN; return; end
  seg = e(lo:hi); pk = max(seg);
  if pk < 6*sn, L = NaN; return; end                    % no pulse clearly above the noise
  i = find(seg > max(0.5*pk, 4.5*sn), 1);               % FIRST strong peak (not a later echo)
  while i < numel(seg) && seg(i+1) >= seg(i), i = i + 1; end
  ja = lo + i - 1 + a;                                  % rough arrival from the matched filter
  env = movmean(abs(ifft(fft(y).*bp_hilb(n, fs))), 13);   % bandpass 34-46 kHz envelope
  en = mean(env(300:1000));                             % envelope noise level
  g1 = max(301, ja - round(0.35e-3*fs)); g2 = min(n, ja + round((dur + 0.5e-3)*fs));
  if g2 <= g1 + 2, L = NaN; return; end
  pe = max(env(g1:g2)); thr = max(0.3*pe, 3*en);
  j = find(env(g1:g2) > thr, 1) + g1 - 1;
  if isempty(j), L = NaN; return; end
  jmin = max(301, j - round(0.25e-3*fs));               % window started inside the pulse: step back
  while j > jmin && env(j-1) > thr, j = j - 1; end
  e0 = env(j-1); e1 = env(j);
  if e1 > e0, L = (j - 1) + (thr - e0)/(e1 - e0); else, L = j; end
end


function H = bp_hilb(n, fs)
  % one-sided bandpass 34-46 kHz (cosine edges 30-34 and 46-50 kHz) -> analytic signal
  f = (0:n-1)'*fs/n; f(f > fs/2) = f(f > fs/2) - fs; af = abs(f);
  H = zeros(n,1); H(af >= 34e3 & af <= 46e3) = 1;
  m = af > 30e3 & af < 34e3; H(m) = 0.5 - 0.5*cos(pi*(af(m) - 30e3)/4e3);
  m = af > 46e3 & af < 50e3; H(m) = 0.5 + 0.5*cos(pi*(af(m) - 46e3)/4e3);
  H = H .* hilb(n);
end


function [tt, pk, nz] = env_time(y, fs)
  n = numel(y); y = y - mean(y(300:1000)); nz = std(y(300:1000));
  env = movmean(abs(ifft(fft(y).*hilb(n))), 13);
  pk = max(env(300:end));
  if pk < max(8*nz, 8), tt = NaN; return; end
  j = find(env(300:end) > 0.3*pk, 1) + 299;
  if isempty(j), tt = NaN; else, tt = j/fs; end
end


function hh = hilb(n)
  hh = zeros(n,1); hh(1) = 1;
  if mod(n,2) == 0, hh(2:n/2) = 2; hh(n/2+1) = 1; else, hh(2:(n+1)/2) = 2; end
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
