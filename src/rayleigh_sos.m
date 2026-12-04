function [h, fm, t] = rayleigh_sos(fc, v_kmh, fs, numSamples, numPaths, seed)
% RAYLEIGH_SOS Flat Rayleigh fading channel via randomized Clarke Sum-of-Sinusoids.
%
% Inputs:
%   fc         - Carrier frequency [Hz] (e.g., 3.5e9)
%   v_kmh      - Mobile speed [km/h] (e.g., 3, 60, 120)
%   fs         - Sampling rate [Hz]
%   numSamples - Number of complex baseband samples to generate
%   numPaths   - Number of multipath sinusoids N >= 32 (default: 64)
%   seed       - (Optional) Non-negative integer seed for reproducible,
%                independent channel realizations
%
% Outputs:
%   h          - Complex channel vector (numSamples x 1), E[|h|^2] = 1
%   fm         - Maximum Doppler frequency [Hz]
%   t          - Time vector [s] (numSamples x 1)

    % --- 1. Input defaults & validation ---
    if nargin < 5 || isempty(numPaths)
        numPaths = 64;
    end
    assert(numPaths >= 32, 'numPaths must be >= 32 per project requirements.');
    assert(fs > 0 && numSamples >= 1, 'fs and numSamples must be positive.');
    assert(fc > 0 && v_kmh >= 0, 'fc must be positive and v_kmh non-negative.');

    % --- 2. Physical Doppler & time grid ---
    c = 3e8;                             % Speed of light [m/s]
    v_ms = v_kmh / 3.6;                  % Convert km/h -> m/s
    fm = (v_ms * fc) / c;                % Max Doppler shift [Hz]
    t = (0:numSamples - 1).' / fs;       % Column time vector [s]

    % --- 3. Local RNG stream (never overwrites caller's global rng) ---
    if nargin >= 6 && ~isempty(seed)
        stream = RandStream('mt19937ar', 'Seed', seed);
        theta = 2 * pi * rand(stream, 1, 1);
        phi   = 2 * pi * rand(stream, 1, numPaths) - pi;
    else
        theta = 2 * pi * rand(1, 1);
        phi   = 2 * pi * rand(1, numPaths) - pi;
    end

    % --- 4. Stratified arrival angles & path Doppler shifts ---
    nIdx  = 0:(numPaths - 1);
    alpha = (2 * pi * nIdx + theta) / numPaths; % Uniformly spaced + random rotation
    fd    = fm * cos(alpha);                    % 1 x numPaths Doppler shifts [Hz]

    % --- 5. Chunked vectorized synthesis (low peak RAM + high speed) ---
    h = complex(zeros(numSamples, 1));
    blockSize  = 50000;
    normFactor = 1 / sqrt(numPaths);            % Guarantees E[|h|^2] = 1

    for startIdx = 1:blockSize:numSamples
        endIdx = min(startIdx + blockSize - 1, numSamples);
        tBlock = t(startIdx:endIdx);            % B x 1
        phase  = 2 * pi * (tBlock * fd) + phi;  % B x numPaths (implicit expansion)
        h(startIdx:endIdx) = normFactor * sum(exp(1j * phase), 2);
    end
end