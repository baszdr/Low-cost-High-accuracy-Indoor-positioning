% Sections 4.2-4.8: all chapter 4 figures and tables from the raw data of S3, S4, S6 and S7
base = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..', 'ips_data');
out  = fullfile(base, 'results_ch4');
S(1) = struct('name','S3','folder','sec4_3_S3_grid_A_20261126','cond','clean grid (A only)','calPick','first');
S(2) = struct('name','S4','folder','sec4_2_S4_grid_ABCD_20261126','cond','clean','calPick','last');
S(3) = struct('name','S6','folder','sec4_8_S6_plastic_20261126','cond','plastic clutter','calPick','last');
S(4) = struct('name','S7','folder','sec4_8_S7_boxes_20261126','cond','cardboard clutter','calPick','last');
% files that were typed with the wrong point (left out everywhere)
excl = {'S6_sigA_x100_y050.mat','S6_sigD_x100_y050.mat', ...    % TX was at (0.75,0.5)
        'S7_sigA_x050_y050_r2.mat','S7_sigD_x050_y050_r2.mat'};  % TX was at (0,0.5)
fs = 500e3;  h = 1.037;  P0 = [0.5 0.5];  thrBase = 20;
Bnom  = [0 0; 1 0; 0 1; 1 1];
Btape = [0 0.07; 1.02 0; 0.035 1.00; 1.00 0.967];
Bfit  = [0.043 0.079; 1.003 0.018; 0.020 0.985; 0.972 0.964];
dur   = struct('A',0.375e-3,'B',1.0e-3,'C',0.65e-3,'D',1.54e-3);
sigs  = 'ABCD';
mNames = {'M1 baseline','M2 +averaging','M3 +calibration','M4 +geometry','M5 xcorr peak','M6 matched filter + first arrival'};
noiseLv = [0 5 10 20 40 80];                % added noise for the noise test (ADC counts RMS)
common6 = [0.5 0.25; 0.25 0.5; 0.75 0.5; 0.5 0.75; 0 0.5; 1 0.5];
% ======================================================================

if ~exist(out,'dir'), mkdir(out); end
logf = fullfile(out,'results_log.txt'); if isfile(logf), delete(logf); end
diary(logf);
set(groot,'defaultAxesFontName','Times New Roman','defaultTextFontName','Times New Roman', ...
    'defaultAxesFontSize',11,'defaultLineLineWidth',1.8);
col = [0 0.40 0.90; 0.95 0.40 0; 0 0.66 0.25; 0.78 0 0.60];   % A blue, B orange, C green, D magenta (bright)
mcol = [0.60 0.35 0.10; 0.95 0.75 0; 0 0.66 0.25; 0 0.40 0.90; 0.95 0.40 0; 0.78 0 0.60];   % M1-M6

% ----------------------------------------------------------------------
% 1) read every session: calibration + all points
% ----------------------------------------------------------------------
P = [];  CAL = struct();
for s = 1:numel(S)
    fold = fullfile(base, S(s).folder);
    if ~exist(fold,'dir'), fprintf('!! folder missing: %s (skipped)\n', fold); continue; end
    L = dir(fullfile(fold, [S(s).name '_sig*.mat']));
    info = parse_names({L.name});
    fprintf('\n=== %s (%s): %d files ===\n', S(s).name, S(s).cond, numel(L));
    for sg = sigs
        % --- calibration file for this signal
        ic = find(info.isCal & info.sig == sg);
        if isempty(ic), continue; end
        [~, o] = sort(info.rep(ic));  ic = ic(o);
        if strcmp(S(s).calPick,'first'), ic = ic(1); else, ic = ic(end); end
        C = load(fullfile(fold, L(ic).name), 'raw');
        T = make_templates(C.raw, fs, dur.(sg));
        Rc = analyse_run(C.raw, T, fs, thrBase, 0);
        T.lcal = Rc.Ll;                                   % first-arrival of the correlation at the centre
        CAL.(S(s).name).(sg) = struct('T',T,'tcal',Rc.t(:),'file',L(ic).name,'pk',Rc.pk,'nz',Rc.nz);
        fprintf('  %s calibration %-22s peaks %s valid %s\n', sg, L(ic).name, ...
            mat2str(round(Rc.pk)), mat2str(Rc.nv));
        % --- measurement points
        ip = find(~info.isCal & info.sig == sg);
        fprintf('  %s: %d point files ', sg, numel(ip));
        for i = ip(:)'
            D = load(fullfile(fold, L(i).name));
            temp = 22; if isfield(D,'temp'), temp = D.temp; end
            note = ""; if isfield(D,'note'), note = string(D.note); end
            R = analyse_run(D.raw, T, fs, thrBase, 0);
            q = struct('sess',S(s).name,'sig',sg,'file',L(i).name, ...
                'x',info.x(i),'y',info.y(i),'rep',info.rep(i),'temp',temp,'note',note, ...
                'excluded',any(strcmp(L(i).name, excl)),'R',R);
            P = [P q];                                           %#ok<AGROW>
            fprintf('.');
        end
        fprintf('\n');
    end
end
if isempty(P), error('No data found. Check the folder names in SETTINGS.'); end

% primary = first good measurement of each point (repeats used for repeatability)
for i = 1:numel(P), P(i).primary = false; end
keys = strcat({P.sess}, '_', {P.sig}, '_', string([P.x]), '_', string([P.y]));
for k = unique(keys)
    j = find(keys == k & ~[P.excluded]);
    if isempty(j), continue; end
    [~, o] = sort([P(j).rep]);  P(j(o(1))).primary = true;
end

% ----------------------------------------------------------------------
% 2) positions with all 6 methods (+ S4 common calibration for S6/S7)
% ----------------------------------------------------------------------
B3nom = [Bnom h*ones(4,1)];  B3fit = [Bfit h*ones(4,1)];
d0nom = sqrt(sum((Bnom - P0).^2,2) + h^2);
d0fit = sqrt(sum((Bfit - P0).^2,2) + h^2);
for i = 1:numel(P)
    R = P(i).R;  c = 331.3 + 0.606*P(i).temp;  K = CAL.(P(i).sess).(P(i).sig);
    tc = K.tcal;  T = K.T;
    d = nan(4,6);
    d(:,1) = 343*R.tb(:);
    d(:,2) = c*R.t(:);
    d(:,3) = c*(R.t(:) - (tc - d0nom/c));
    d(:,4) = c*(R.t(:) - (tc - d0fit/c));
    d(:,5) = d0fit + c*(R.Lc(:) - T.s0(:))/fs;
    d(:,6) = d0fit + c*(R.Ll(:) - T.lcal(:))/fs;
    est = nan(6,2);  nb = zeros(1,6);
    for m = 1:6
        if m <= 3, BB = B3nom; else, BB = B3fit; end
        [est(m,:), nb(m)] = solve_pos(BB, d(:,m), P0);
    end
    P(i).d = d;  P(i).est = est;  P(i).nb = nb;
    P(i).err = sqrt(sum((est - [P(i).x P(i).y]).^2, 2))'*1e3;
    % common calibration from S4 (envelope method only)
    P(i).errC = NaN;
    if isfield(CAL,'S4') && isfield(CAL.S4, P(i).sig)
        dC = c*(R.t(:) - (CAL.S4.(P(i).sig).tcal - d0fit/c));
        pC = solve_pos(B3fit, dC, P0);
        P(i).errC = norm(pC - [P(i).x P(i).y])*1e3;
    end
    % true distances (fitted geometry) for ranging analysis
    P(i).dtrue = sqrt(sum((Bfit - [P(i).x P(i).y]).^2,2) + h^2);
end

% ----------------------------------------------------------------------
% 3) summary per session / signal / method
% ----------------------------------------------------------------------
rows = {};
fprintf('\n\n================ SUMMARY (primary points, mm) ================\n');
fprintf('%-4s %-3s %-17s %4s %7s %7s %7s %7s\n','Sess','Sig','Method','n','mean','RMSE','95%','max');
for s = 1:numel(S)
    for sg = sigs
        sel = strcmp({P.sess},S(s).name) & [P.sig] == sg & [P.primary];
        if ~any(sel), continue; end
        E = vertcat(P(sel).err);
        for m = 1:6
            st = stats(E(:,m));
            fprintf('%-4s %-3s %-17s %4d %7.1f %7.1f %7.1f %7.1f\n', S(s).name, sg, mNames{m}, st);
            rows(end+1,:) = {S(s).name, S(s).cond, sg, mNames{m}, st(1), st(2), st(3), st(4), st(5)}; %#ok<SAGROW>
        end
    end
end
Tsum = cell2table(rows,'VariableNames',{'session','condition','signal','method','n','mean_mm','RMSE_mm','p95_mm','max_mm'});

% all points table
rows = {};
for i = 1:numel(P)
    rows(end+1,:) = {P(i).sess, P(i).sig, P(i).x, P(i).y, P(i).rep, P(i).primary, P(i).excluded, ...
        char(P(i).note), P(i).est(4,1), P(i).est(4,2), P(i).err(1), P(i).err(2), P(i).err(3), ...
        P(i).err(4), P(i).err(5), P(i).err(6), P(i).errC, P(i).nb(4), ...
        P(i).R.pk(1), P(i).R.pk(2), P(i).R.pk(3), P(i).R.pk(4), P(i).file}; %#ok<SAGROW>
end
Tpts = cell2table(rows,'VariableNames',{'session','signal','x_m','y_m','repeat','primary','excluded', ...
    'note','xest_M4','yest_M4','eM1','eM2','eM3','eM4','eM5','eM6','eM4_S4cal','beacons_M4', ...
    'peak1','peak2','peak3','peak4','file'});

% ----------------------------------------------------------------------
% 4) S3 beacon geometry (nominal / tape / fitted with 2-fold cross-validation)
% ----------------------------------------------------------------------
G = [];
s3 = strcmp({P.sess},'S3') & [P.sig] == 'A' & [P.primary];
if any(s3)
    X  = [[P(s3).x]' [P(s3).y]'];  Tm = (arrayfun(@(q) q.R.t(:)', P(s3), 'UniformOutput', false));
    Tm = vertcat(Tm{:});  tc = CAL.S3.A.tcal;  c = 331.3 + 0.606*22;
    Enom  = eval_cal(Bnom,  h, c, Tm, X, tc, P0);
    Etape = eval_cal(Btape, h, c, Tm, X, tc, P0);
    n = size(X,1);  half = mod((1:n)',2) == 1;  Efit = nan(n,1);
    for fold = 1:2
        tr = half; if fold == 2, tr = ~half; end
        [Bf, kf] = fit_beacons(Tm(tr,:), X(tr,:), c, h, Bnom);
        Efit(~tr) = eval_fit(Bf, kf, h, c, Tm(~tr,:), X(~tr,:));
    end
    [Ball, kall] = fit_beacons(Tm, X, c, h, Bnom);
    EfitAll = eval_fit(Ball, kall, h, c, Tm, X);
    G = struct('X',X,'Enom',Enom,'Etape',Etape,'Efit',Efit,'Ball',Ball);
    fprintf('\n================ S3 GEOMETRY (mm) ================\n');
    fprintf('%-30s %4s %7s %7s %7s %7s\n','Beacon positions','n','mean','RMSE','95%','max');
    fprintf('%-30s %4d %7.1f %7.1f %7.1f %7.1f\n','nominal 1 m square',stats(Enom));
    fprintf('%-30s %4d %7.1f %7.1f %7.1f %7.1f\n','tape measured',stats(Etape));
    fprintf('%-30s %4d %7.1f %7.1f %7.1f %7.1f\n','fitted (2-fold cross-valid.)',stats(Efit));
    fprintf('Fitted beacons (cm): '); fprintf('(%.1f, %.1f) ', 100*Ball'); fprintf('\n');
    vv = round([stats(Enom);stats(Etape);stats(Efit)],1);
    Tgeo = table({'nominal 1 m square';'tape measured';'fitted (cross-validated)'}, vv(:,1), vv(:,2), vv(:,3), ...
        vv(:,4), vv(:,5), 'VariableNames',{'geometry','n','mean_mm','RMSE_mm','p95_mm','max_mm'});

    % fig 02: bars
    f = figure('Position',[100 100 560 380]);
    v = [stats(Enom); stats(Etape); stats(Efit)];
    b = bar(v(:,3:4)); b(1).FaceColor = col(1,:); b(2).FaceColor = [1 0.65 0.1];
    set(gca,'XTickLabel',{'Nominal square','Tape measured','Fitted from data'}); grid on
    ylabel('Position error (mm)'); legend({'RMSE','95 %'},'Location','northoutside','Orientation','horizontal');
    bar_labels(b, '%.1f');                                % number on every bar
    title('Effect of beacon geometry (S3, signal A, 25 points)');   % placed above the legend when saved
    save_png(f, out, 'fig02_S3_geometry_bars');

    % fig 03: error vectors nominal vs fitted
    f = figure('Position',[100 100 900 420]);
    [pN] = positions_cal(Bnom, h, c, Tm, tc, P0);  [pF] = positions_fit(Ball, kall, h, c, Tm);
    subplot(1,2,1); error_vectors(X, pN, Bnom, 10, sprintf('Nominal geometry, RMSE %.1f mm', v(1,3)));
    subplot(1,2,2); error_vectors(X, pF, Ball, 10, sprintf('Fitted geometry, RMSE %.1f mm', sqrt(mean(EfitAll.^2,'omitnan'))));
    save_png(f, out, 'fig03_S3_error_vectors');
end

% ----------------------------------------------------------------------
% 5) fig 01: received waveforms + spectra of A-D (S4 calibration, beacon 1)
% ----------------------------------------------------------------------
if isfield(CAL,'S4')
    f = figure('Position',[100 100 900 760]); rows = {};
    % fixed places: 4 rows, time axis numbers only under the last row, room for each title
    % and room at the top for the figure title
    rowY = [0.725 0.51 0.295 0.08];  hR = 0.155;
    for k = 1:4
        sg = sigs(k); if ~isfield(CAL.S4, sg), continue; end
        C = load(fullfile(base, 'sec4_2_S4_grid_ABCD_20261126', CAL.S4.(sg).file), 'raw');
        w = mean(double(squeeze(C.raw(:,:,1))) - mean(double(C.raw(300:1000,:,1)),1), 2);
        j = round(CAL.S4.(sg).tcal(1)*fs);
        idx = max(1, j - round(0.2e-3*fs)) : min(4000, j + round(2.5e-3*fs));
        t = (idx - j)/fs*1e3;
        axes('Position', [0.11 rowY(k) 0.36 hR]); plot(t, w(idx), 'Color', col(k,:), 'LineWidth', 0.8); grid on; xlim([t(1) t(end)]);
        ylabel('ADC counts'); title(sprintf('Signal %s', sg));
        if k == 4, xlabel('Time from arrival (ms)'); else, set(gca, 'XTickLabel', []); end
        seg = w(idx) .* hann_win(numel(idx));
        nf = 2^14; Y = abs(fft(seg, nf)); fr = (0:nf-1)'*fs/nf;
        Ydb = 20*log10(Y/max(Y) + 1e-6);
        axes('Position', [0.61 rowY(k) 0.36 hR]); plot(fr/1e3, Ydb, 'Color', col(k,:)); grid on;
        xlim([20 60]); ylim([-50 3]); ylabel('dB'); set(gca, 'YTick', [-40 -20 0]);
        if k < 4, set(gca, 'XTickLabel', []); end
        half = fr < fs/2; [~, ipk] = max(Ydb.*half - 1e3*~half);
        lo = ipk; while lo > 1 && Ydb(lo-1) > -10, lo = lo - 1; end
        hi = ipk; while hi < nf/2 && Ydb(hi+1) > -10, hi = hi + 1; end
        bw10 = (fr(hi) - fr(lo))/1e3;
        title(sprintf('-10 dB width %.1f kHz', bw10));      % was a text inside the plot (covered the curve)
        rows(end+1,:) = {sg, 1e3*dur.(sg), fr(ipk)/1e3, bw10, round(CAL.S4.(sg).pk(1)), ...
            round(20*log10(CAL.S4.(sg).pk(1)/max(CAL.S4.(sg).nz(1),eps)),1)}; %#ok<SAGROW>
        if k == 4, xlabel('Frequency (kHz)'); end
    end
    annotation('textbox', [0 0.95 1 0.05], 'String', ...            % figure title, in its own space at the top
        'Received signals A-D at beacon SIG1 (S4 calibration, mean of 50 bursts)', 'EdgeColor', 'none', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', 12, 'FitBoxToText', 'off');
    save_png(f, out, 'fig01_signals_waveform_spectrum');
    Tsig = cell2table(rows, 'VariableNames', {'signal','tx_duration_ms','peak_freq_kHz', ...
        'width_10dB_kHz','peak_B1_counts','SNR_B1_dB'});
    fprintf('\n================ SIGNALS (S4 calibration, beacon 1) ================\n'); disp(Tsig)
end

% ----------------------------------------------------------------------
% 6) S4: CDF per signal, error maps, method comparison
% ----------------------------------------------------------------------
s4 = strcmp({P.sess},'S4') & [P.primary];
if any(s4)
    % fig 04: CDF signals (M4 = live method) and M5 (xcorr)
    f = figure('Position',[100 100 900 380]);
    for mm = [4 6]
        subplot(1,2,(mm==6)+1); hold on; grid on
        for k = 1:4
            sel = s4 & [P.sig] == sigs(k); if ~any(sel), continue; end
            E = vertcat(P(sel).err); e = sort(E(~isnan(E(:,mm)),mm));
            stairs([0; e], [0; (1:numel(e))'/numel(e)], 'Color', col(k,:), 'LineWidth', 1.5);
        end
        xlabel('Position error (mm)'); ylabel('Fraction of points'); ylim([0 1.02]);
        legend({'A burst','B chirp','C Barker-13','D m-sequence'},'Location','southeast');
        title(sprintf('S4, %s', mNames{mm}));
    end
    save_png(f, out, 'fig04_S4_cdf_signals');
    rows = {};
    for k = 1:4
        sel = s4 & [P.sig] == sigs(k); if ~any(sel), continue; end
        E = vertcat(P(sel).err); a4 = stats(E(:,4)); a6 = stats(E(:,6));
        rows(end+1,:) = {sigs(k), a4(1), a4(2), a4(3), a4(4), a4(5), a6(3), a6(4), a6(5), ...
            100*mean(E(:,4) < 10), 100*mean(E(:,6) < 10)}; %#ok<SAGROW>
    end
    Tfig4 = cell2table(rows, 'VariableNames', {'signal','n','mean_M4','RMSE_M4','p95_M4','max_M4', ...
        'RMSE_M6','p95_M6','max_M6','pct_below_10mm_M4','pct_below_10mm_M6'});
    Tfig4{:,2:end} = round(Tfig4{:,2:end},1);

    % fig 05: error maps per signal (M4)
    f = figure('Position',[100 100 900 760]);
    allE = vertcat(P(s4).err); cmax = ceil(max(allE(:,4))/5)*5;
    % 4 big maps with space between them; one colour bar on the right for all four
    pos4 = [0.09 0.54 0.35 0.39; 0.53 0.54 0.35 0.39; 0.09 0.07 0.35 0.39; 0.53 0.07 0.35 0.39];
    for k = 1:4
        sel = find(s4 & [P.sig] == sigs(k)); if isempty(sel), continue; end
        axes('Position', pos4(k,:));
        X = [[P(sel).x]' [P(sel).y]']; Pe = vertcat(arrayfun(@(q) q.est(4,:), P(sel), 'UniformOutput', false));
        Pe = vertcat(Pe{:}); E = vertcat(P(sel).err); E = E(:,4);
        error_map(X, Pe, E, Bfit, cmax, 10);
        if k <= 2, xlabel(''); end                         % x title only under the lower maps
        if mod(k, 2) == 0, ylabel(''); end                 % y title only left of the left maps
        title(sprintf('%s: RMSE %.1f, max %.1f mm', sigs(k), sqrt(mean(E.^2,'omitnan')), max(E)));   % one short line
    end
    axD = gca;  cb = colorbar('Position', [0.905 0.07 0.02 0.86]);  cb.Label.String = 'Position error (mm)';
    set(axD, 'Position', pos4(4,:));                       % the colour bar must not make map D smaller
    save_png(f, out, 'fig05_S4_error_maps');

    % fig 06: method comparison (RMSE, log scale)
    f = figure('Position',[100 100 820 420]);
    V = nan(6,4);
    fprintf('\n================ METHOD COMPARISON S4 (RMSE / 95%% / max, mm) ================\n');
    fprintf('%-17s','Method'); fprintf('   %-18s', 'A','B','C','D'); fprintf('\n');
    for m = 1:6
        fprintf('%-17s', mNames{m});
        for k = 1:4
            sel = s4 & [P.sig] == sigs(k); if ~any(sel), fprintf('   %-18s','-'); continue; end
            E = vertcat(P(sel).err); st = stats(E(:,m)); V(m,k) = st(3);
            fprintf('   %5.1f / %5.1f / %5.1f', st(3), st(4), st(5));
        end
        fprintf('\n');
    end
    Tmeth = array2table(round(V,1), 'VariableNames', {'A_RMSE','B_RMSE','C_RMSE','D_RMSE'}, 'RowNames', mNames);
    b = bar(V); for k = 1:4, b(k).FaceColor = col(k,:); end
    set(gca,'YScale','log','XTick',1:6,'XTickLabel',{'M1','M2','M3','M4','M5','M6'}); grid on   % M1-M6 as in the methods table
    xlabel('Processing method');
    set(b, 'BaseValue', 1); ylim([1 1e4]);                  % log scale: bars start at 1 mm
    set(gca, 'YTick', [1 10 100 1000 10000], 'YTickLabel', {'1','10','100','1000','10000'});
    bar_labels(b, '%.1f');                                  % RMSE value on top of every bar
    ylabel('RMSE (mm, log scale)'); legend({'A','B','C','D'},'Location','northoutside','Orientation','horizontal');
    title('Effect of each processing step (S4, same raw data)');    % placed above the legend when saved
    save_png(f, out, 'fig06_method_comparison');

    % fig 07: CDF of the methods for signal D (and A)
    f = figure('Position',[100 100 900 380]);
    for kk = 1:2
        sg = 'AD'; sg = sg(kk); subplot(1,2,kk); hold on; grid on
        sel = s4 & [P.sig] == sg; if ~any(sel), continue; end
        E = vertcat(P(sel).err); lc = mcol;
        for m = 1:6
            e = sort(E(~isnan(E(:,m)),m));
            stairs([0; e], [0; (1:numel(e))'/numel(e)], 'Color', lc(m,:), 'LineWidth', 1.4);
        end
        set(gca,'XScale','log'); xlim([0.5 1000]); ylim([0 1.02]);
        set(gca,'XTick',[1 10 100 1000],'XTickLabel',{'1','10','100','1000'});
        xlabel('Position error (mm, log scale)'); ylabel('Fraction of points');
        legend({'M1','M2','M3','M4','M5','M6'},'Location','southeast'); title(sprintf('S4, signal %s', sg));
    end
    save_png(f, out, 'fig07_cdf_methods');
end

% ----------------------------------------------------------------------
% 7) 3 vs 4 beacons (S4, M4 and M5)
% ----------------------------------------------------------------------
Tbcn = table();
if any(s4)
    cases = {'4 beacons','without B1','without B2','without B3','without B4','nearest 3','residual rule'};
    fprintf('\n================ 3 vs 4 BEACONS, S4 (RMSE mm) ================\n');
    fprintf('%-14s','Case'); fprintf('%9s', 'A M4','D M4','A M6','D M6'); fprintf('\n');
    V = nan(7,4); kk = 0;
    for mm = [4 6]
        for sg = 'AD'
            kk = kk + 1; sel = find(s4 & [P.sig] == sg); E = nan(numel(sel),7);
            for i = 1:numel(sel)
                q = P(sel(i)); E(i,:) = beacon_cases(B3fit, q.d(:,mm), [q.x q.y], P0);
            end
            V(:,kk) = sqrt(mean(E.^2,1,'omitnan'))';
        end
    end
    for r = 1:7, fprintf('%-14s', cases{r}); fprintf('%9.1f', V(r,:)); fprintf('\n'); end
    Tbcn = array2table(round(V,1),'VariableNames',{'A_M4','D_M4','A_M6','D_M6'},'RowNames',cases);
    f = figure('Position',[100 100 760 380]);
    b = bar(V(:,[1 2])); b(1).FaceColor = col(1,:); b(2).FaceColor = col(4,:);
    set(gca,'XTick',1:7,'XTickLabel',{'All 4','No SIG1','No SIG2','No SIG3','No SIG4','Nearest 3','Residual'},'XTickLabelRotation',30); grid on; ylabel('RMSE (mm)');
    bar_labels(b, '%.1f');
    legend({'A','D'},'Location','northoutside','Orientation','horizontal'); title('Number of beacons (S4, envelope method M4)');
    save_png(f, out, 'fig08_beacons_3vs4');
end

% ----------------------------------------------------------------------
% 8) clutter: S4 clean vs S6 plastic vs S7 cardboard, same 6 points
% ----------------------------------------------------------------------
Tclu = table();
if any(s4)
    sessC = {'S4','S6','S7'}; condC = {'clean','plastic','cardboard'};
    mlist = {4,'M4 envelope'; 5,'M5 xcorr peak'; 6,'M6 matched filter'; 7,'M4, S4 calibration'};
    rows = {};
    fprintf('\n================ CLUTTER, same 6 points (mm) ================\n');
    RM = nan(3,2,size(mlist,1));
    for im = 1:size(mlist,1)
        for kk = 1:2
            sg = 'AD'; sg = sg(kk);
            e = nan(6,3);
            for ss = 1:3
                for pnt = 1:6
                    j = find(strcmp({P.sess},sessC{ss}) & [P.sig] == sg & [P.primary] & ...
                        abs([P.x]-common6(pnt,1))<1e-6 & abs([P.y]-common6(pnt,2))<1e-6, 1);
                    if isempty(j), continue; end
                    if mlist{im,1} == 7
                        if ss == 1, e(pnt,ss) = P(j).err(4); else, e(pnt,ss) = P(j).errC; end
                    else
                        e(pnt,ss) = P(j).err(mlist{im,1});
                    end
                end
                RM(ss,kk,im) = sqrt(mean(e(:,ss).^2,'omitnan'));
            end
            for ss = 2:3
                dlt = e(:,ss) - e(:,1); [tt, pp] = paired_t(dlt);
                fprintf('%-20s %s  %-9s vs clean: RMSE %5.1f -> %5.1f  mean change %+5.1f mm  worse at %d/6  p = %.3f\n', ...
                    mlist{im,2}, sg, condC{ss}, RM(1,kk,im), RM(ss,kk,im), mean(dlt,'omitnan'), sum(dlt>0), pp);
                rows(end+1,:) = {mlist{im,2}, sg, condC{ss}, RM(1,kk,im), RM(ss,kk,im), ...
                    mean(dlt,'omitnan'), sum(dlt>0), tt, pp}; %#ok<SAGROW>
            end
        end
    end
    Tclu = cell2table(rows,'VariableNames',{'method','signal','condition','RMSE_clean','RMSE_cond', ...
        'mean_change_mm','points_worse','t','p'});
    f = figure('Position',[100 100 900 380]);
    for ip = 1:2
        im = 2*ip - 1;  subplot(1,2,ip); M = RM(:,:,im)';
        b = bar(M); b(1).FaceColor = [0.1 0.70 0.30]; b(2).FaceColor = [1 0.65 0]; b(3).FaceColor = [0.80 0.30 0.10];
        set(gca,'XTick',1:2,'XTickLabel',{'Signal A','Signal D'}); grid on; ylabel('RMSE (mm)');
        ylim([0 max(M(:))*1.3]); bar_labels(b, '%.1f');
        if ip == 1, legend({'S4 clean','S6 plastic','S7 boxes'},'Location','northwest'); end   % one legend (same colours in b)
        title(sprintf('Clutter, 6 common points, %s', mlist{im,2}));
    end
    save_png(f, out, 'fig09_clutter_bars');
end

% ----------------------------------------------------------------------
% 9) ranging error and signal level vs distance (S4)
% ----------------------------------------------------------------------
if any(s4)
    f = figure('Position',[100 100 900 380]); mk = 'osd^';
    for kk = 1:2
        sg = 'AD'; sg = sg(kk); subplot(1,2,kk); hold on; grid on
        sel = find(s4 & [P.sig] == sg);
        for b = 1:4
            dt = arrayfun(@(q) q.dtrue(b), P(sel)); dm = arrayfun(@(q) q.d(b,6), P(sel));
            plot(dt, (dm - dt)*1e3, mk(b), 'MarkerSize', 5);
        end
        xlabel('True distance (m)'); ylabel('Ranging error (mm)');
        ylim([-15 35]);                                 % empty band at the top for the legend
        legend({'SIG1','SIG2','SIG3','SIG4'},'Location','north','NumColumns',2); title(sprintf('Ranging error, signal %s (M6)', sg));
    end
    save_png(f, out, 'fig10_ranging_error_vs_distance');

    f = figure('Position',[100 100 900 380]);
    for kk = 1:2
        sg = 'AD'; sg = sg(kk); subplot(1,2,kk); hold on; grid on
        sel = find(s4 & [P.sig] == sg);
        for b = 1:4
            dt = arrayfun(@(q) q.dtrue(b), P(sel));
            snr = arrayfun(@(q) 20*log10(q.R.pk(b)/max(q.R.nz(b),eps)), P(sel));
            plot(dt, snr, mk(b), 'MarkerSize', 5);
        end
        xlabel('True distance (m)'); ylabel('Peak SNR (dB)');
        legend({'SIG1','SIG2','SIG3','SIG4'},'Location','northeast'); title(sprintf('Signal level, signal %s', sg));
    end
    save_png(f, out, 'fig11_snr_vs_distance');
    rows = {};
    for sg = 'AD'
        sel = find(s4 & [P.sig] == sg);
        for b = 1:4
            dt = arrayfun(@(q) q.dtrue(b), P(sel));
            e4 = (arrayfun(@(q) q.d(b,4), P(sel)) - dt)*1e3; e6 = (arrayfun(@(q) q.d(b,6), P(sel)) - dt)*1e3;
            snr = arrayfun(@(q) 20*log10(q.R.pk(b)/max(q.R.nz(b),eps)), P(sel));
            rows(end+1,:) = {sg, sprintf('B%d',b), min(dt), max(dt), mean(e4,'omitnan'), std(e4,'omitnan'), ...
                mean(e6,'omitnan'), std(e6,'omitnan'), min(snr), median(snr)}; %#ok<SAGROW>
        end
    end
    Trng = cell2table(rows, 'VariableNames', {'signal','beacon','dist_min_m','dist_max_m', ...
        'bias_M4_mm','std_M4_mm','bias_M6_mm','std_M6_mm','SNR_min_dB','SNR_median_dB'});
    Trng{:,3:end} = round(Trng{:,3:end},2);
    fprintf('\n================ RANGING PER BEACON (S4) ================\n'); disp(Trng)
end

% ----------------------------------------------------------------------
% 9b) noise test: white noise added to the S4 raw data (calibration stays clean)
%     shows the processing gain of the matched filter (M6) over the envelope (M4)
% ----------------------------------------------------------------------
Tnoise = table();
if any(s4)
    rng(1);  nL = numel(noiseLv);
    fprintf('\n================ NOISE TEST, S4 (noise added to raw data) ================\n');
    res = struct();
    for sg = 'AD'
        sel = find(s4 & [P.sig] == sg);  K = CAL.S4.(sg);  T = K.T;  tc = K.tcal;
        EE = nan(numel(sel), nL);  EX = EE;  SN = nan(numel(sel), nL);
        for i = 1:numel(sel)
            q = P(sel(i));  X = [q.x q.y];  c = 331.3 + 0.606*q.temp;
            D = load(fullfile(base, 'sec4_2_S4_grid_ABCD_20261126', q.file), 'raw');
            for il = 1:nL
                if noiseLv(il) == 0, Rn = q.R; else, Rn = analyse_run(D.raw, T, fs, thrBase, noiseLv(il)); end
                pE = solve_pos(B3fit, c*(Rn.t(:) - (tc - d0fit/c)), P0);
                pX = solve_pos(B3fit, d0fit + c*(Rn.Ll(:) - T.lcal(:))/fs, P0);
                EE(i,il) = norm(pE - X)*1e3;  EX(i,il) = norm(pX - X)*1e3;
                SN(i,il) = 20*log10(min(q.R.pk) / sqrt(median(q.R.nz)^2 + noiseLv(il)^2));
            end
            fprintf('.');
        end
        fprintf(' %s done\n', sg);
        res.(sg) = struct('EE',EE,'EX',EX,'SN',SN);
    end
    rows = {};
    for il = 1:nL
        r = {noiseLv(il)};
        for sg = 'AD'
            Q = res.(sg);  fE = 100*mean(~isnan(Q.EE(:,il)));  fX = 100*mean(~isnan(Q.EX(:,il)));
            r = [r, {median(Q.SN(:,il)), fE, sqrt(mean(Q.EE(:,il).^2,'omitnan')), fX, sqrt(mean(Q.EX(:,il).^2,'omitnan'))}]; %#ok<AGROW>
        end
        rows(end+1,:) = r; %#ok<SAGROW>
    end
    Tnoise = cell2table(rows, 'VariableNames', {'added_noise_counts', ...
        'A_SNR_weakest_dB','A_found_pct_M4','A_RMSE_M4','A_found_pct_M6','A_RMSE_M6', ...
        'D_SNR_weakest_dB','D_found_pct_M4','D_RMSE_M4','D_found_pct_M6','D_RMSE_M6'});
    Tnoise{:,:} = round(Tnoise{:,:},1);
    disp(Tnoise)
    f = figure('Position',[100 100 900 380]);
    subplot(1,2,1); hold on; grid on
    plot(noiseLv, Tnoise.A_found_pct_M4, '--o', 'Color', col(1,:));
    plot(noiseLv, Tnoise.A_found_pct_M6, '-o',  'Color', col(1,:), 'MarkerFaceColor', col(1,:));
    plot(noiseLv, Tnoise.D_found_pct_M4, '--s', 'Color', col(4,:));
    plot(noiseLv, Tnoise.D_found_pct_M6, '-s',  'Color', col(4,:), 'MarkerFaceColor', col(4,:));
    xlabel('Added noise (counts RMS)'); ylabel('Points found (%)'); ylim([0 105]); xlim([0 max(noiseLv)]);
    title('Detection under noise');
    subplot(1,2,2); hold on; grid on
    plot(noiseLv, Tnoise.A_RMSE_M4, '--o', 'Color', col(1,:));
    plot(noiseLv, Tnoise.A_RMSE_M6, '-o',  'Color', col(1,:), 'MarkerFaceColor', col(1,:));
    plot(noiseLv, Tnoise.D_RMSE_M4, '--s', 'Color', col(4,:));
    plot(noiseLv, Tnoise.D_RMSE_M6, '-s',  'Color', col(4,:), 'MarkerFaceColor', col(4,:));
    set(gca,'YScale','log'); xlabel('Added noise (counts RMS)'); ylabel('RMSE (mm)'); ylim([1 3000]); xlim([0 max(noiseLv)]);
    set(gca,'YTick',[1 10 100 1000],'YTickLabel',{'1','10','100','1000'});
    legend({'A, M4','A, M6','D, M4','D, M6'}, 'Location','northwest');   % dashed = envelope M4, solid = matched filter M6
    title('Accuracy under noise');
    save_png(f, out, 'fig12_noise_test');
end

% ----------------------------------------------------------------------
% 10) repeatability (all points measured more than once)
% ----------------------------------------------------------------------
rows = {};
fprintf('\n================ REPEATABILITY (M4 and M6) ================\n');
for k = unique(keys)
    j = find(keys == k & ~[P.excluded]);
    if numel(j) < 2, continue; end
    E4 = arrayfun(@(q) q.err(4), P(j)); E5 = arrayfun(@(q) q.err(6), P(j));
    Pe = vertcat(arrayfun(@(q) q.est(4,:), P(j), 'UniformOutput', false)); Pe = vertcat(Pe{:});
    spread = max(sqrt(sum((Pe - mean(Pe,1)).^2,2)))*1e3;
    fprintf('%-5s %s (%.2f, %.2f) n=%d  errors M4 %s  M6 %s  spread %.1f mm\n', P(j(1)).sess, P(j(1)).sig, ...
        P(j(1)).x, P(j(1)).y, numel(j), mat2str(round(E4,1)), mat2str(round(E5,1)), spread);
    rows(end+1,:) = {P(j(1)).sess, P(j(1)).sig, P(j(1)).x, P(j(1)).y, numel(j), ...
        mean(E4), std(E4), mean(E5), std(E5), spread}; %#ok<SAGROW>
end
Trep = table();
if ~isempty(rows)
    Trep = cell2table(rows,'VariableNames',{'session','signal','x_m','y_m','n','meanE_M4','stdE_M4', ...
        'meanE_M6','stdE_M6','max_spread_mm'});
end

% ----------------------------------------------------------------------
% 11) save tables
% ----------------------------------------------------------------------
writetable(Tsum, fullfile(out,'summary.csv'));
writetable(Tpts, fullfile(out,'all_points.csv'));
if ~isempty(Tclu), writetable(Tclu, fullfile(out,'clutter_paired.csv')); end
if ~isempty(Tbcn), writetable(Tbcn, fullfile(out,'beacons_3vs4.csv'),'WriteRowNames',true); end
if ~isempty(Trep), writetable(Trep, fullfile(out,'repeatability.csv')); end
xl = fullfile(out,'all_tables.xlsx'); if isfile(xl), delete(xl); end
try
    writetable(Tsum, xl, 'Sheet', 'summary');  writetable(Tpts, xl, 'Sheet', 'all points');
    if ~isempty(Tclu), writetable(Tclu, xl, 'Sheet', 'clutter'); end
    if ~isempty(Tbcn), writetable(Tbcn, xl, 'Sheet', 'beacons', 'WriteRowNames', true); end
    if ~isempty(Trep), writetable(Trep, xl, 'Sheet', 'repeatability'); end
    if ~isempty(G), writetable(Tgeo, xl, 'Sheet', 'fig02 geometry S3'); end
    if exist('Tsig','var'),  writetable(Tsig,  xl, 'Sheet', 'fig01 signals'); end
    if exist('Tfig4','var'), writetable(Tfig4, xl, 'Sheet', 'fig04-05 signals accuracy'); end
    if exist('Tmeth','var'), writetable(Tmeth, xl, 'Sheet', 'fig06-07 methods', 'WriteRowNames', true); end
    if exist('Trng','var'),  writetable(Trng,  xl, 'Sheet', 'fig10-11 ranging'); end
    if ~isempty(Tnoise),     writetable(Tnoise, xl, 'Sheet', 'fig12 noise test'); end
catch ME
    fprintf('Excel file not written (%s) - the CSV files are there.\n', ME.message);
end
save(fullfile(out,'results.mat'),'P','CAL','G','Tsum','Tclu','Tbcn','Trep','Tnoise');
write_guide(fullfile(out,'figure_guide.txt'));
fprintf('\nExcluded (mislabelled) files: %s\n', strjoin(excl, ', '));
fprintf('Done. Everything is in %s\n', out);
diary off

% ======================================================================
% functions
% ======================================================================
function info = parse_names(names)
  n = numel(names); info.sig = repmat(' ',1,n); info.isCal = false(1,n);
  info.x = nan(1,n); info.y = nan(1,n); info.rep = ones(1,n);
  for i = 1:n
    tk = regexp(names{i}, '^S\d+_sig([A-D])_(calib|x\d+_y\d+)(?:_r\d+)?\.mat$', 'tokens', 'once');
    if isempty(tk), continue; end
    info.sig(i) = tk{1};
    if strcmp(tk{2}, 'calib'), info.isCal(i) = true;
    else
      xy = regexp(tk{2}, 'x(\d+)_y(\d+)', 'tokens', 'once');
      info.x(i) = str2double(xy{1})/100; info.y(i) = str2double(xy{2})/100;
    end
    r = regexp(names{i}, '_r(\d+)\.mat$', 'tokens', 'once');
    if ~isempty(r), info.rep(i) = str2double(r{1}); end
  end
end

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

function R = analyse_run(raw, T, fs, thr, addnz)
  % addnz > 0: white noise (ADC counts RMS) is added to every burst (noise test)
  [n, N, nb] = size(raw);
  R.t = nan(1,nb); R.pk = nan(1,nb); R.nz = nan(1,nb); R.nv = zeros(1,nb); R.nvx = zeros(1,nb);
  R.tb = nan(1,nb); R.Lc = nan(1,nb); R.Lf = nan(1,nb); R.Ll = nan(1,nb);
  for b = 1:nb
    tk = nan(N,1); pk = nan(N,1); nz = nan(N,1); Lc = nan(N,1); Lf = nan(N,1); Ll = nan(N,1);
    for k = 1:N
      y = double(raw(:,k,b));
      if addnz > 0, y = y + addnz*randn(n,1); end
      [tk(k), pk(k), nz(k)] = env_time(y, fs);
      if k == 1, R.tb(b) = thr_time(y, fs, thr); end
      if ~isnan(tk(k)), [Lc(k), Lf(k)] = xc_lag(y, T.tpl{b}, T.a(b), tk(k), fs); end
      Ll(k) = mf_first(y, T.tpl{b}, T.a(b), T.dur, fs);
    end
    R.nv(b) = sum(~isnan(tk)); R.pk(b) = median(pk); R.nz(b) = median(nz); R.nvx(b) = sum(~isnan(Ll));
    if R.nv(b) >= N/2
      R.t(b) = median(tk,'omitnan'); R.Lc(b) = median(Lc,'omitnan'); R.Lf(b) = median(Lf,'omitnan');
    end
    if R.nvx(b) >= N/2, R.Ll(b) = median(Ll,'omitnan'); end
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

function tt = thr_time(y, fs, thr)
  y = y - mean(y(300:1000));
  j = find(abs(y(300:end)) > thr, 1) + 299;
  if isempty(j), tt = NaN; else, tt = j/fs; end
end

function [Lc, Lf] = xc_lag(y, tpl, a, tk, fs)
  % r(i) = sum_m y(i+m-1)*tpl(m): i = 1-based start index of the template in y
  n = numel(y); M = numel(tpl); nfft = 8192;
  y = y - mean(y(300:1000));
  r = real(ifft(fft(y,nfft) .* conj(fft(tpl,nfft))));
  e = abs(ifft(fft(r).*hilb(nfft)));
  ie = round(tk*fs) - a;  W = round(0.4e-3*fs);
  lo = max(1, ie - W); hi = min(n - M + 1, ie + W);
  if hi <= lo + 2, Lc = NaN; Lf = NaN; return; end
  [~, k] = max(e(lo:hi)); ic = lo + k - 1;
  Lc = ic + parab(e, ic);
  hw = round(fs/40e3/2);  lo2 = max(lo, ic - hw); hi2 = min(hi, ic + hw);
  [~, k] = max(r(lo2:hi2)); ifn = lo2 + k - 1;
  Lf = ifn + parab(r, ifn);
end

function dlt = parab(v, i)
  if i <= 1 || i >= numel(v), dlt = 0; return; end
  a = v(i-1); b = v(i); c = v(i+1); den = a - 2*b + c;
  if den == 0, dlt = 0; else, dlt = 0.5*(a - c)/den; end
  dlt = max(-0.5, min(0.5, dlt));
end

function hh = hilb(n)
  hh = zeros(n,1); hh(1) = 1;
  if mod(n,2) == 0, hh(2:n/2) = 2; hh(n/2+1) = 1; else, hh(2:(n+1)/2) = 2; end
end

function w = hann_win(n)
  w = 0.5 - 0.5*cos(2*pi*(0:n-1)'/(n-1));
end

function [p, nb] = solve_pos(B, d, P0)
  ok = ~isnan(d(:)); nb = sum(ok);
  if nb < 3, p = [NaN NaN]; return; end
  p = trilat(B(ok,:), d(ok), P0);
end

function p = trilat(B, d, p)
  d = d(:);
  for it = 1:30
    dx = p(1) - B(:,1); dy = p(2) - B(:,2);
    rr = sqrt(dx.^2 + dy.^2 + B(:,3).^2);
    J = [dx./rr, dy./rr]; dp = -(J \ (rr - d)); p = p + dp';
    if norm(dp) < 1e-7, break; end
  end
end

function E = beacon_cases(B, d, X, P0)
  % 4 beacons, each set of 3, nearest 3, residual rule (2 cm)
  E = nan(1,7); d = d(:);
  if sum(~isnan(d)) == 4
    p = trilat(B, d, P0); E(1) = norm(p - X)*1e3;
    for b = 1:4
      k = setdiff(1:4, b); p3 = trilat(B(k,:), d(k), P0); E(1+b) = norm(p3 - X)*1e3;
    end
    [~, far] = max(d); k = setdiff(1:4, far); p3 = trilat(B(k,:), d(k), P0); E(6) = norm(p3 - X)*1e3;
    res = rms_res(B, d, p);
    if res <= 0.02, E(7) = E(1);
    else
      best = inf;
      for b = 1:4
        k = setdiff(1:4, b); p3 = trilat(B(k,:), d(k), P0); r3 = rms_res(B(k,:), d(k), p3);
        if r3 < best, best = r3; E(7) = norm(p3 - X)*1e3; end
      end
    end
  elseif sum(~isnan(d)) == 3
    k = find(~isnan(d)); p3 = trilat(B(k,:), d(k), P0); E(:) = norm(p3 - X)*1e3;
  end
end

function r = rms_res(B, d, p)
  rr = sqrt((B(:,1)-p(1)).^2 + (B(:,2)-p(2)).^2 + B(:,3).^2); r = sqrt(mean((rr - d).^2));
end

function st = stats(e)
  e = e(~isnan(e)); n = numel(e);
  if n == 0, st = [0 NaN NaN NaN NaN]; return; end
  s = sort(e); q = 1 + 0.95*(n-1); lo = floor(q); hi = ceil(q);
  p95 = s(lo) + (q - lo)*(s(hi) - s(lo));
  st = [n mean(e) sqrt(mean(e.^2)) p95 max(e)];
end

function [t, p] = paired_t(dlt)
  dlt = dlt(~isnan(dlt)); n = numel(dlt);
  if n < 2, t = NaN; p = NaN; return; end
  t = mean(dlt)/(std(dlt)/sqrt(n)); df = n - 1;
  p = betainc(df/(df + t^2), df/2, 0.5);           % two-sided
end

function E = eval_cal(Bxy, h, c, Tm, X, tc, P0)
  P = positions_cal(Bxy, h, c, Tm, tc, P0); E = sqrt(sum((P - X).^2,2))*1e3;
end

function P = positions_cal(Bxy, h, c, Tm, tc, P0)
  B = [Bxy h*ones(4,1)]; d0 = sqrt(sum((Bxy - P0).^2,2) + h^2); off = tc(:) - d0/c;
  P = nan(size(Tm,1),2);
  for i = 1:size(Tm,1), P(i,:) = solve_pos(B, c*(Tm(i,:)' - off), P0); end
end

function E = eval_fit(Bxy, k, h, c, Tm, X)
  P = positions_fit(Bxy, k, h, c, Tm); E = sqrt(sum((P - X).^2,2))*1e3;
end

function P = positions_fit(Bxy, k, h, c, Tm)
  B = [Bxy h*ones(4,1)]; P = nan(size(Tm,1),2);
  for i = 1:size(Tm,1), P(i,:) = solve_pos(B, c*Tm(i,:)' - k, [0.5 0.5]); end
end

function [Bxy, k] = fit_beacons(Tm, X, c, h, Binit)
  Bxy = Binit; k = zeros(4,1);
  for b = 1:4
    m = c*Tm(:,b); ok = ~isnan(m); Xo = X(ok,:); mo = m(ok); q = [Binit(b,:) 0];
    for it = 1:50
      dx = q(1) - Xo(:,1); dy = q(2) - Xo(:,2); r = sqrt(dx.^2 + dy.^2 + h^2);
      J = [dx./r, dy./r, ones(size(r))]; dq = -(J \ (r + q(3) - mo)); q = q + dq';
      if norm(dq) < 1e-9, break; end
    end
    Bxy(b,:) = q(1:2); k(b) = q(3);
  end
end

function error_vectors(X, Pe, Bxy, sc, ttl)
  % beacons (black squares, names outside the grid), test points (small open circles),
  % error arrows sc times longer (write "arrows 10 times longer" in the caption)
  hold on; grid on; axis equal
  plot(Bxy(:,1), Bxy(:,2), 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
  for b = 1:4
    if Bxy(b,1) < 0.5, ha = 'right'; dx = -0.05; else, ha = 'left'; dx = 0.05; end
    if Bxy(b,2) < 0.5, va = 'top';   dy = -0.05; else, va = 'bottom'; dy = 0.05; end
    text(Bxy(b,1) + dx, Bxy(b,2) + dy, sprintf('SIG%d', b), 'HorizontalAlignment', ha, 'VerticalAlignment', va);
  end
  plot(X(:,1), X(:,2), 'o', 'Color', [0.45 0.45 0.45], 'MarkerFaceColor', 'w', 'MarkerSize', 5, 'LineWidth', 1);
  quiver(X(:,1), X(:,2), sc*(Pe(:,1)-X(:,1)), sc*(Pe(:,2)-X(:,2)), 0, 'Color', [0.85 0 0], 'LineWidth', 1.3, 'MaxHeadSize', 0.3);
  xlim([-0.3 1.3]); ylim([-0.3 1.3]); set(gca, 'XTick', 0:0.5:1, 'YTick', 0:0.5:1);
  xlabel('x (m)'); ylabel('y (m)');
  title(ttl);
end

function error_map(X, Pe, E, Bxy, cmax, sc)
  hold on; grid on; axis equal
  plot(Bxy(:,1), Bxy(:,2), 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
  scatter(X(:,1), X(:,2), 90, E, 'filled', 'MarkerEdgeColor', [0.3 0.3 0.3]);
  quiver(X(:,1), X(:,2), sc*(Pe(:,1)-X(:,1)), sc*(Pe(:,2)-X(:,2)), 0, 'k', 'LineWidth', 1, 'MaxHeadSize', 0.3);
  try, colormap(turbo); catch, colormap(jet); end; caxis([0 cmax]);     % one colour bar for all maps (fig 05)
  xlim([-0.15 1.15]); ylim([-0.15 1.15]); xlabel('x (m)'); ylabel('y (m)');
end

function save_png(f, out, name)
  set(f, 'Color', 'w'); fn = fullfile(out, [name '.png']);
  ax = findall(f, 'type', 'axes');                      % hide the axes toolbar icons in the PNG
  for k = 1:numel(ax), try, ax(k).Toolbar.Visible = 'off'; catch, end, end
  drawnow;
  save_big(f, fn);                                      % big, clear and colourful, 600 dpi (functions at the end)
  fprintf('  saved %s.png\n', name);
end

function bar_labels(b, fmt)
  % value above every bar (single and grouped bars). The numbers are turned 90 degrees when the
  % bars are narrow on the printed figure (it is made fig_width_cm wide when saved), and the y axis is
  % made high enough so that no number touches the top of the plot.
  FS = 12;  ax = get(b(1), 'Parent');  f = ancestor(ax, 'figure');
  nb = numel(b);  ng = numel(get(b(1), 'YData'));  gw = min(0.8, nb/(nb + 1.5));
  if nb == 1, bw = get(b(1), 'BarWidth'); else, bw = gw/nb; end
  uf = get(f, 'Units');  set(f, 'Units', 'centimeters');  pf = get(f, 'Position');  set(f, 'Units', uf);
  sc = fig_width_cm()/pf(3);                             % size on paper / size on screen
  u = get(ax, 'Units');  set(ax, 'Units', 'centimeters');  pc = get(ax, 'Position')*sc;  set(ax, 'Units', u);
  pitch = pc(3)*bw/diff(get(ax, 'XLim'));                % width of one bar on paper, cm
  cw = 0.5*FS/72*2.54;                                   % width of one character, cm
  txt = {};  X = [];  Y = [];
  for k = 1:nb
    y = get(b(k), 'YData');
    if isprop(b(k), 'XEndPoints'), x = get(b(k), 'XEndPoints');
    elseif nb == 1, x = 1:ng;
    else, x = (1:ng) - gw/2 + (2*k - 1)*gw/(2*nb);
    end
    for i = 1:ng
      if isnan(y(i)), continue; end
      fk = fmt;  if abs(y(i)) >= 100 && strcmp(fmt, '%.1f'), fk = '%.0f'; end
      txt{end+1} = sprintf(fk, y(i));  X(end+1) = x(i);  Y(end+1) = y(i); %#ok<AGROW>
    end
  end
  if isempty(txt), return; end
  L = max(cellfun(@numel, txt))*cw;  rot = L > 0.95*pitch;
  if rot, FS = 10; cw = 0.5*FS/72*2.54; L = max(cellfun(@numel, txt))*cw; end   % upright numbers: 10 pt, no overlap
  for i = 1:numel(txt)
    if rot
      text(ax, X(i), Y(i), [' ' txt{i}], 'Rotation', 90, 'HorizontalAlignment', 'left', ...
          'VerticalAlignment', 'middle', 'FontSize', FS, 'Tag', 'barLabel');
    else
      text(ax, X(i), Y(i), txt{i}, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
          'FontSize', FS, 'Tag', 'barLabel');
    end
  end
  if rot, lh = L + cw; else, lh = 1.4*FS/72*2.54; end
  fr = min(0.6, lh/(pc(4)*1.1));                          % part of the plot height used by a number
  yl = get(ax, 'YLim');  ymax = max(Y);
  if strcmp(get(ax, 'YScale'), 'log')
    l1 = log10(yl(1));  top = 10^(l1 + (log10(ymax) - l1)/(0.97 - fr));
  else
    top = yl(1) + (ymax - yl(1))/(0.97 - fr);
  end
  if top > yl(2), set(ax, 'YLim', [yl(1) top]); end
end

function write_guide(fn)
  g = {
  'fig01 signals waveform spectrum  | 4.2 | shape and frequency content of A-D            | sheet fig01 signals'
  'fig02 S3 geometry bars           | 4.3 | nominal vs tape vs fitted beacon positions    | sheet fig02 geometry S3'
  'fig03 S3 error vectors           | 4.3 | error arrows x10, nominal vs fitted geometry  | sheet fig02 geometry S3'
  'fig04 S4 cdf signals             | 4.5 | fraction of points below an error, A-D        | sheet fig04-05 signals accuracy'
  'fig05 S4 error maps              | 4.4 | error at each of the 25 points, per signal    | sheet all points'
  'fig06 method comparison          | 4.6 | RMSE after each processing step (log scale)   | sheet fig06-07 methods'
  'fig07 cdf methods                | 4.6 | same as fig06 as CDF, signals A and D         | sheet fig06-07 methods'
  'fig08 beacons 3vs4               | 4.7 | 4 beacons vs each set of 3                    | sheet beacons'
  'fig09 clutter bars               | 4.8 | no objects / plastic / boxes, same 6 points   | sheet clutter'
  'fig10 ranging error vs distance  | 4.2 | distance error per beacon vs distance         | sheet fig10-11 ranging'
  'fig11 snr vs distance            | 4.2 | signal-to-noise ratio per beacon vs distance  | sheet fig10-11 ranging'
  'fig12 noise test                 | 4.6 | envelope (M4) vs matched filter (M6) with noise| sheet fig12 noise test'};
  fid = fopen(fn, 'w'); fprintf(fid, 'figure | section | shows | table\n');
  fprintf(fid, '%s\n', g{:}); fclose(fid);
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
