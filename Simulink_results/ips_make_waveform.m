function [x, t] = ips_make_waveform(type, P)
%IPS_MAKE_WAVEFORM  Transmit drive signal (square wave) at the simulation rate.
%   type: 'burst' | 'chirp' | 'barker' | 'mseq'

fs = P.fsim; f0 = P.f0;
switch lower(type)
    case 'burst'
        T = P.Ncyc / f0;
        t = (0:round(T*fs)-1)'/fs;
        phase = 2*pi*f0*t;
    case 'chirp'
        T = P.chirp_T;
        t = (0:round(T*fs)-1)'/fs;
        k = (P.chirp_f2 - P.chirp_f1) / T;
        phase = 2*pi*(P.chirp_f1*t + 0.5*k*t.^2);
    case 'barker'
        code = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];          % Barker-13
        [phase, t] = bpsk_phase(code, P);
    case 'mseq'
        code = mseq(P.mseq_order);
        [phase, t] = bpsk_phase(code, P);
    otherwise
        error('Unknown waveform type: %s', type);
end
x = sign(sin(phase));
x(x == 0) = 1;
end

function [phase, t] = bpsk_phase(code, P)
fs = P.fsim; f0 = P.f0;
Tc = P.cyc_per_chip / f0;                      % chip duration
nc = round(Tc*fs);
t = (0:nc*numel(code)-1)'/fs;
chip = repelem(code(:), nc);
phase = 2*pi*f0*t + pi*(chip < 0);             % 180 deg flips
end

function c = mseq(m)
% Maximal-length sequence from a Fibonacci LFSR (taps for m = 3..7).
taps = {[], [], [3 2], [4 3], [5 3], [6 5], [7 6]};
tp = taps{m};
reg = ones(1, m);
N = 2^m - 1; c = zeros(1, N);
for k = 1:N
    c(k) = reg(end);
    fb = mod(sum(reg(tp)), 2);
    reg = [fb reg(1:end-1)];
end
c = 2*c - 1;
end
