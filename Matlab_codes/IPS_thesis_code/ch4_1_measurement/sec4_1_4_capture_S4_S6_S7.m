% Section 4.1.4: capture of a grid session (signals A-D): raw data saved per point, live position estimate
port    = "COM7";
sess    = "S7";                             % S5 = objects/clutter/noise
sigs    = ["A" "D"];                        % best burst + best code
Nb      = 20;                               % bursts per beacon per point
Ncal    = 50;                               % bursts per beacon for calibration
temp    = 22;                               % room temperature in C ('t' to change)
askNote = true;                             % asks for a note at every point
h       = 1.037;
B = [0.043 0.079 h;                         % SIG1  (fitted from S3 data)
     1.003 0.018 h;                         % SIG2
     0.020 0.985 h;                         % SIG3
     0.972 0.964 h];                        % SIG4
P0 = [0.5 0.5];                             % calibration point (centre)
fw = "v2b: TIM1 table, CPU-updated; A 15cyc, B chirp 38-42k 40cyc, C Barker13 2cyc/chip, D m31 2cyc/chip; 500 kS/s";

folder = fullfile('C:\Users\Public\ips_data', sess + "_" + string(datestr(now,'yyyymmdd')));
if ~exist(folder,'dir'), mkdir(folder); end
save(fullfile(folder,'setup.mat'),'B','Nb','Ncal','P0','sigs','fw');
logFile = fullfile(folder,'log.csv');
if ~isfile(logFile)
    fid = fopen(logFile,'w');
    fprintf(fid,'file,time,signal,x_m,y_m,temp_C,bursts,note\n');
    fclose(fid);
end

clear s; delete(serialportfind)
s = serialport(port,115200); s.Timeout = 5;
off = struct(); res = []; npt = 0;
fig = figure('Name','Live result');

while true
    v = input('Point [x y] | c = calibration | t = temperature | Enter = stop: ','s');
    if isempty(v), break; end
    if strcmpi(v,'t'), temp = input('Room temperature (C): '); continue; end
    isCal = strcmpi(v,'c');
    if isCal
        tag = P0; N = Ncal; order = sigs;
    else
        tag = str2num(v); N = Nb;                       %#ok<ST2NM>
        if numel(tag) ~= 2, disp('Type it like [0.25 0.5]'); continue; end
        npt = npt + 1;
        if mod(npt,2) == 0, order = fliplr(sigs); else, order = sigs; end
    end
    if askNote, note = string(input('Note: ','s')); else, note = ""; end
    cc = 331.3 + 0.606*temp;
    disp('  measuring... do not touch');

    for si = 1:numel(order)
        sig = char(order(si));
        try
            raw = grab(s, sig, N);
        catch ME
            fprintf('  signal %s: %s - repeat this point\n', sig, ME.message);
            flush(s); continue
        end

        if isCal
            name = sprintf('%s_sig%s_calib', sess, sig);
        else
            name = sprintf('%s_sig%s_x%03d_y%03d', sess, sig, ...
                round(tag(1)*100), round(tag(2)*100));
        end
        f = fullfile(folder, [name '.mat']); r = 2;
        while isfile(f)
            f = fullfile(folder, sprintf('%s_r%d.mat', name, r)); r = r + 1;
        end
        fs = 500e3; signal = sig; t_capture = datetime('now');
        save(f,'raw','fs','signal','tag','temp','t_capture','B','note','fw');
        fid = fopen(logFile,'a');
        fprintf(fid,'%s,%s,%s,%.3f,%.3f,%.1f,%d,%s\n', f, string(t_capture), ...
            sig, tag(1), tag(2), temp, N, note);
        fclose(fid);

        [t, pk, nv] = arrival_times(raw);
        ok = ~isnan(t);
        if isCal
            fprintf('  %s: peaks %s valid %s', sig, mat2str(round(pk')), mat2str(nv'));
            if ~all(ok), fprintf('  -> missing %s, repeat c\n', mat2str(find(~ok)')); continue; end
            d0 = sqrt(sum((B(:,1:2) - tag).^2, 2) + B(:,3).^2);
            off.(sig) = t - d0/cc;
            fprintf('  offsets (mm) %s\n', mat2str(round(off.(sig)'*cc*1e3,1)));
        else
            if ~isfield(off, sig), fprintf('  %s: calibrate first (c)\n', sig); continue; end
            if sum(ok) < 3
                fprintf('  %s: only %d beacons, peaks %s\n', sig, sum(ok), mat2str(round(pk'))); continue
            end
            d = cc*(t - off.(sig));
            p = trilat(B(ok,:), d(ok), P0);
            e = norm(p - tag)*1e3;
            fprintf('  %s: %d beacons (%.3f, %.3f) error %5.1f mm   peaks %s\n', ...
                sig, sum(ok), p, e, mat2str(round(pk')));
            res(end+1,:) = [tag find(sigs == string(sig)) p e sum(ok)];   %#ok<SAGROW>
            if ~isvalid(fig), fig = figure('Name','Live result'); end
            figure(fig);
            dd = d; dd(~ok) = NaN;
            show(B, dd, tag, p, sprintf('Signal %s, true (%.2f, %.2f), error %.1f mm', sig, tag, e));
        end
    end
end
clear s

if ~isempty(res)
    save(fullfile(folder,'live_results.mat'),'res','sigs','off','B');
    fprintf('\n%-8s %6s %7s %7s %7s\n', 'Signal', 'points', 'mean', 'RMSE', 'max');
    for si = 1:numel(sigs)
        R = res(res(:,3) == si, :);
        if isempty(R), continue; end
        fprintf('%-8s %6d %7.1f %7.1f %7.1f  mm\n', sigs(si), size(R,1), ...
            mean(R(:,6)), sqrt(mean(R(:,6).^2)), max(R(:,6)));
    end
end
disp('Session ended. Back up the folder!')

% ================= functions =================
function raw = grab(s, sig, N)
  raw = zeros(4000, N, 4, 'uint16');
  flush(s); write(s, lower(sig), "char"); pause(0.03);      % select the signal
  for b = 1:4
    for k = 1:N
      flush(s); write(s, char('0'+b), "char");
      hdr = read(s, 2, "uint16");
      if numel(hdr) < 2 || hdr(1) ~= 23205 || hdr(2) ~= 4000
          error('bad frame on beacon %d', b);
      end
      raw(:,k,b) = read(s, 4000, "uint16");
      pause(0.05);
    end
  end
end

function [t, pk, nv] = arrival_times(raw)
  [~, N, nb] = size(raw); t = nan(nb,1); pk = zeros(nb,1); nv = zeros(nb,1);
  for b = 1:nb
    tk = nan(N,1); pp = zeros(N,1);
    for k = 1:N, [tk(k), pp(k)] = env_time(double(raw(:,k,b))); end
    nv(b) = sum(~isnan(tk)); pk(b) = median(pp);
    if nv(b) >= N/2, t(b) = median(tk, 'omitnan'); end
  end
end

function [tt, pk] = env_time(y)
  fs = 500e3; n = numel(y);
  y  = y - mean(y(300:1000));  nz = std(y(300:1000));
  h = zeros(n,1); h(1) = 1; h(2:n/2) = 2; h(n/2+1) = 1;
  env = movmean(abs(ifft(fft(y).*h)), 13);
  pk = max(env(300:end));
  if pk < max(8*nz, 8), tt = NaN; return; end
  j = find(env(300:end) > 0.3*pk, 1) + 299;
  if isempty(j), tt = NaN; else, tt = j/fs; end
end

function p = trilat(B, d, p)
  for it = 1:20
    dx = p(1) - B(:,1); dy = p(2) - B(:,2);
    rr = sqrt(dx.^2 + dy.^2 + B(:,3).^2);
    J  = [dx./rr, dy./rr];
    dp = -(J \ (rr - d));
    p  = p + dp';
    if norm(dp) < 1e-6, break; end
  end
end

function show(B, d, tag, p, ttl)
  clf; hold on; grid on; axis equal
  th = linspace(0, 2*pi, 200);
  for b = 1:size(B,1)
    plot(B(b,1), B(b,2), 'ks', 'MarkerFaceColor', 'k');
    text(B(b,1) + 0.04, B(b,2) + 0.04, sprintf('B%d', b));
    if isnan(d(b)), continue; end
    r = sqrt(max(d(b)^2 - B(b,3)^2, 0));
    plot(B(b,1) + r*cos(th), B(b,2) + r*sin(th), 'LineWidth', 1);
  end
  rectangle('Position', [0 0 1 1], 'LineStyle', '--');
  h1 = plot(tag(1), tag(2), 'g+', 'MarkerSize', 16, 'LineWidth', 2);
  h2 = plot(p(1), p(2), 'rx', 'MarkerSize', 14, 'LineWidth', 2);
  legend([h1 h2], {'true', 'estimate'}, 'Location', 'southoutside', 'Orientation', 'horizontal');
  xlim([-0.3 1.3]); ylim([-0.3 1.3]); xlabel('x (m)'); ylabel('y (m)'); title(ttl);
  drawnow
end
