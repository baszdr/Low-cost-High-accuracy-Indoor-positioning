% Section 4.1.4: system check before a session (5 bursts per beacon: noise, peak and arrival time)
port = "COM7"; N = 5;                      % 5 bursts per beacon
clear s; delete(serialportfind)
try
    s = serialport(port, 115200); s.Timeout = 5;
catch
    disp('FAIL: COM port not available - check USER USB cable / COM number'); return
end
allok = true; tarr = nan(4,1);
fprintf('\n beacon |  mean | noise |  peak | arrival ms | result\n');
for b = 1:4
    pk = nan(N,1); t = nan(N,1); mn = nan(N,1); nz = nan(N,1); clip = false;
    for k = 1:N
        flush(s); write(s, char('0'+b), "char");
        hdr = read(s, 2, "uint16");
        if numel(hdr) < 2 || hdr(1) ~= 23205
            fprintf('FAIL: bad frame from board on beacon %d - replug USB\n', b);
            clear s; return
        end
        x = double(read(s, hdr(2), "uint16"));
        mn(k) = mean(x(300:1000)); y = x - mn(k);
        nz(k) = std(y(300:1000)); pk(k) = max(abs(y(300:end)));
        clip = clip || min(x) < 50 || max(x) > 4045;
        i = find(abs(y(300:end)) > 40, 1) + 299;
        if ~isempty(i), t(k) = i/500; end
        pause(0.08);
    end
    msg = "OK";
    if median(mn) < 1950 || median(mn) > 2150
        msg = "NO POWER / WIRING (mean not ~2048)";
    elseif median(nz) > 6
        msg = "TOO NOISY";
    elseif median(pk) < 40
        msg = "NO BURST (transmitter / cable / angle)";
    elseif clip
        msg = "CLIPPING (signal too strong)";
    elseif std(t,'omitnan') > 0.03
        msg = "UNSTABLE arrival";
    end
    if msg ~= "OK", allok = false; end
    tarr(b) = median(t,'omitnan');
    fprintf('   %d    | %5.0f | %5.1f | %5.0f |   %6.3f   | %s\n', b, median(mn), ...
        median(nz), median(pk), tarr(b), msg);
    fprintf('          arrivals of the 5 bursts: %s\n', mat2str(round(t',3)));
end
clear s
if allok
    fprintf('\nALL OK. Arrival spread between beacons: %.3f ms\n', max(tarr)-min(tarr));
    disp('(At the centre the spread should be small, about 0.1 ms or less.)');
else
    disp(' ');
    disp('NOT OK - fix the lines marked above before measuring.');
end