function [rx, S] = ips_run_fast(P, F, tx, tagXY, seed, noiseOn)
%IPS_RUN_FAST  Same calculation as the Simulink model, written as vector code (faster).
if nargin < 6, noiseOn = true; end
S  = ips_scene(P, F, tagXY, seed, noiseOn);

nS  = floor(S.Tstop*P.fsim + 1e-9) + 1;          % simulation steps t = 0 .. Tstop
txp = zeros(nS, 1);
m   = min(nS, numel(tx));  txp(1:m) = tx(1:m);
src = filter(F.bT, F.aT, txp);                    % MA40S4S transducer

% microphone noise: same generator, seed and order as ips_assign
nN = ceil(S.Tstop*P.fsim) + 2;
rs = RandStream('mt19937ar', 'Seed', S.seeds(1));

ratio = round(P.fsim / P.fs_adc);
iAdc  = 1:ratio:nS;                               % ADC sampling instants
LSB   = P.Vref / 2^P.nbits;
nB    = numel(S.nD);
rx    = zeros(numel(iAdc), nB);
for k = 1:nB
    w = sqrt(S.noiseVar) * randn(rs, nN, 1);
    y = S.gD(k) * delay(src, S.nD(k)) + S.gR(k) * delay(src, S.nR(k)) + w(1:nS);
    v = filter(F.bB, F.aB, y) + P.Vbias;          % beacon amplifier + bias
    v = v(iAdc);                                  % sample-and-hold
    v = min(max(v, 0), P.Vref);                   % ADC range
    rx(:, k) = LSB * round(v / LSB);              % 12-bit quantiser
end
end

function y = delay(x, n)
% Delay block: y(t) = x(t - n), zero before
y = [zeros(n, 1); x(1:end-n)];
end
