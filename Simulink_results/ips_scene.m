function S = ips_scene(P, F, tagXY, seedBase, noiseOn)
%IPS_SCENE  Path delays and gains for one tag position (inputs of the Simulink model).

if nargin < 5, noiseOn = true; end
c  = 331.3 + 0.606*P.T_air;                 % true speed of sound
nB = size(P.B, 1);                          % always simulate 4 beacons
S.d  = zeros(1, nB);
S.nD = zeros(1, nB); S.gD = zeros(1, nB);
S.nR = ones(1, nB);  S.gR = zeros(1, nB);

for k = 1:nB
    pb = [P.B(k,:) P.h];
    pt = [tagXY 0];
    d  = norm(pb - pt);
    S.d(k)  = d;
    S.nD(k) = max(1, round(d/c*P.fsim));
    S.gD(k) = path_gain(P, d, P.h/d);
    if P.block_on && k == P.block_beacon
        S.gD(k) = S.gD(k) * P.block_att;
    end
    if P.refl_on
        img = pt;
        if P.refl_axis == 'x', img(1) = 2*P.refl_pos - pt(1);
        else,                  img(2) = 2*P.refl_pos - pt(2); end
        dr = norm(pb - img);
        S.nR(k) = max(1, round(dr/c*P.fsim));
        S.gR(k) = P.refl_gamma * path_gain(P, dr, P.h/dr);
    end
end

% Noise: white noise at the microphone output, scaled so that its std after
% the beacon filter equals P.sigma_out
if noiseOn
    S.noiseVar = P.sigma_out^2 / F.noise_gain;
else
    S.noiseVar = 0;
end
S.seeds = seedBase + (1:nB)*101;

% Record length
dmax    = max([S.d, S.nR/P.fsim*c]);
S.Tstop = dmax/c + P.tx_dur + P.Tstop_extra;
S.c     = c;
end

function g = path_gain(P, d, cosTh)
% Pressure (Pa) -> microphone voltage (V): spherical spreading, air absorption
% and the transmitter beam pattern (-6 dB at P.beam6dB off the vertical axis).
% The square drive has a fundamental of 4/pi; pi/4 normalises it to P.P0.
th  = acosd(min(1, max(-1, cosTh)));
bp = 10^(-6/20 * (th/P.beam6dB)^2);
g = (pi/4) * P.S_mic * P.P0 / d * 10^(-P.alpha_dB*d/20) * bp;
end
