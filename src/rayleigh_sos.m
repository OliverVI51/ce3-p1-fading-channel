function [h, fm, t] = rayleigh_sos(fc, v_kmh, fs, numSamples, numPaths, seed)
% RAYLEIGH_SOS Flat Rayleigh fading channel via Zheng & Xiao (2003) improved Clarke SoS.
%
% Inputs:
%   fc         - Carrier frequency [Hz] (e.g., 3.5e9)
%   v_kmh      - Mobile speed [km/h] (e.g., 3, 60, 120)
%   fs         - Sampling rate [Hz]
%   numSamples - Number of complex baseband samples to generate
%   numPaths   - Sinusoids per quadrature branch M >= 32 (default: 32, i.e., 4M = 128 paths)
%   seed       - (Optional) Non-negative integer seed for local RandStream
%
% Outputs:
%   h          - Complex channel vector (numSamples x 1), E[|h|^2] = 1
%   fm         - Maximum Doppler frequency [Hz]
%   t          - Time vector [s] (numSamples x 1)

    if nargin < 5 || isempty(numPaths)
        numPaths = 32;
    end
    assert(numPaths >= 32, 'numPaths (M) must be >= 32 per project requirements.');
    assert(fs > 0 && numSamples >= 1, 'fs and numSamples must be positive.');
    assert(fc > 0 && v_kmh >= 0, 'fc must be positive and v_kmh non-negative.');

    c = 3e8;
    fm = ((v_kmh / 3.6) * fc) / c;
    t = (0:numSamples - 1).' / fs;

    % Local RNG stream (keeps caller's global rng untouched)
    if nargin >= 6 && ~isempty(seed)
        stream = RandStream('mt19937ar', 'Seed', seed);
        theta = 2 * pi * rand(stream, 1, 1) - pi;
        phi   = 2 * pi * rand(stream, 1, numPaths) - pi;
        psi   = 2 * pi * rand(stream, 1, numPaths) - pi;
    else
        theta = 2 * pi * rand(1, 1) - pi;
        phi   = 2 * pi * rand(1, numPaths) - pi;
        psi   = 2 * pi * rand(1, numPaths) - pi;
    end

    % Zheng & Xiao (2003) quadrature angles in (0, pi/2) -> distinct positive Doppler shifts
    nIdx  = 1:numPaths;
    alpha = (2 * pi * nIdx - pi + theta) / (4 * numPaths);
    fd_I  = fm * cos(alpha);
    fd_Q  = fm * sin(alpha);

    % Chunked vectorized synthesis
    h = complex(zeros(numSamples, 1));
    blockSize  = 50000;
    normFactor = 1 / sqrt(numPaths); % Var(I) = 0.5, Var(Q) = 0.5 => E[|h|^2] = 1

    for startIdx = 1:blockSize:numSamples
        endIdx = min(startIdx + blockSize - 1, numSamples);
        tBlock = t(startIdx:endIdx);
        hI = normFactor * sum(cos(2 * pi * (tBlock * fd_I) + phi), 2);
        hQ = normFactor * sum(cos(2 * pi * (tBlock * fd_Q) + psi), 2);
        h(startIdx:endIdx) = complex(hI, hQ);
    end
end