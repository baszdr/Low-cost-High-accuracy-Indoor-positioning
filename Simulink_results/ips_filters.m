function F = ips_filters(P)
%IPS_FILTERS  Transducer resonance and beacon amplifier as discrete filters.

fs = P.fsim;

% Transducer resonance
w0 = 2*pi*P.f0/fs;
al = sin(w0)/(2*P.Q_tx);
b  = [al 0 -al];
a  = [1+al, -2*cos(w0), 1-al];
F.bT = b/a(1);  F.aT = a/a(1);

% Beacon band-pass (inverting gain, HPF from R1-C2, LPF from R2-C1)
wH = 2*pi*P.fH;  wL = 2*pi*P.fL;
num_s = [-P.G_amp/wH, 0];                  % -G * s/wH
den_s = conv([1/wH 1], [1/wL 1]);          % (1+s/wH)(1+s/wL)
[F.bB, F.aB] = bilinear_tf(num_s, den_s, fs);

% Noise gain of the beacon filter (sum of squared impulse response)
imp = [1; zeros(round(5e-3*fs)-1, 1)];
hB  = filter(F.bB, F.aB, imp);
F.noise_gain = sum(hB.^2);

% Gain of the whole receive chain at f0 (for reports)
z = exp(1j*2*pi*P.f0/fs);
F.gain_f0 = abs(polyval(F.bB, z)/polyval(F.aB, z));
end

function [bz, az] = bilinear_tf(bs, as, fs)
% Bilinear transform s = K (z-1)/(z+1), K = 2 fs, for polynomials in s.
N  = max(numel(bs), numel(as)) - 1;
bs = [zeros(1, N+1-numel(bs)) bs];
as = [zeros(1, N+1-numel(as)) as];
K  = 2*fs;
bz = zeros(1, N+1); az = zeros(1, N+1);
for i = 0:N                       % coefficient of s^(N-i)
    p = N - i;
    term = 1;
    for k = 1:p,     term = conv(term, [1 -1]); end
    for k = 1:N-p,   term = conv(term, [1  1]); end
    bz = bz + bs(i+1) * K^p * term;
    az = az + as(i+1) * K^p * term;
end
bz = bz/az(1); az = az/az(1);
end
