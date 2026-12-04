function validate_rayleigh()
% VALIDATE_RAYLEIGH Validates rayleigh_sos.m (PDF, J0, LCR, AFD) at fc = 3.5 GHz

%% 1. Simulation parameters (fixed seeds for reproducibility)
fc          = 3.5e9;            % Carrier frequency [Hz]
speeds_kmh  = [3, 60, 120];     % Mobile speeds [km/h]
numPaths    = 64;               % N >= 32 paths
samplesPerCycle = 100;          % fs = 100 * fm (prevents missed level crossings)
numCycles   = 3000;             % 3000 Doppler cycles per speed
numSamples  = samplesPerCycle * numCycles; % 300,000 samples
seeds       = [11, 22, 33];     % One fixed seed per speed

rho_dB      = -15:2.5:5;        % Normalized threshold range [dB]
rho_lin     = 10.^(rho_dB / 20);

scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    figDir = fullfile(pwd, 'figures');
else
    repoRoot = fileparts(fileparts(scriptPath)); % src/validate_rayleigh.m -> repo root
    figDir = fullfile(repoRoot, 'figures');
end
if ~exist(figDir, 'dir')
    mkdir(figDir);
end

colors = lines(length(speeds_kmh));
markers = {'o', 's', '^'};

%% 2. Sanity & Limiting-Case Checks (Printed to Command Window)
fprintf('=== Rayleigh SoS Validation Summary (fc = %.1f GHz, N = %d) ===\n', fc/1e9, numPaths);

% Limiting case: v = 0 km/h -> static channel across time
[h_static, fm_static] = rayleigh_sos(fc, 0, 1000, 1000, numPaths, 99);
assert(fm_static == 0 && max(abs(diff(h_static))) < 1e-12, 'Static limit failed.');
fprintf('[PASS] Limiting case v = 0 km/h: fm = %.2f Hz, max time variation = %.2e\n', ...
    fm_static, max(abs(diff(h_static))));

%% 3. Run Validation Across All Three Speeds
fig1 = figure('Name', 'Rayleigh Envelope PDF', 'Position', [100 100 1100 360]);
fig2 = figure('Name', 'Rayleigh Autocorrelation', 'Position', [120 120 1050 420]);
fig3 = figure('Name', 'Rayleigh LCR and AFD', 'Position', [140 140 1050 420]);

r_grid = linspace(0, 3.2, 300);
pdf_theory = 2 * r_grid .* exp(-r_grid.^2); % Rayleigh PDF for E[r^2] = 1

for idx = 1:length(speeds_kmh)
    v = speeds_kmh(idx);
    fm_expected = ((v / 3.6) * fc) / 3e8;
    fs = samplesPerCycle * fm_expected;
    T_sim = numSamples / fs;

    [h, fm] = rayleigh_sos(fc, v, fs, numSamples, numPaths, seeds(idx));
    r = abs(h);

    % --- Check I/Q Gaussian moments & 10 dB fade fraction ---
    frac_10dB_sim = mean(r.^2 < 0.1);
    frac_10dB_thy = 1 - exp(-0.1);
    fprintf('v = %3d km/h | fm = %6.2f Hz | E[|h|^2]=%.4f | Var(I)=%.4f, Var(Q)=%.4f | P(|h|^2<-10dB)=%.4f (thy %.4f)\n', ...
        v, fm, mean(r.^2), var(real(h)), var(imag(h)), frac_10dB_sim, frac_10dB_thy);

    % --- Figure 1: Envelope Histogram vs. Rayleigh PDF ---
    figure(fig1);
    subplot(1, 3, idx);
    histogram(r, 55, 'Normalization', 'pdf', ...
        'FaceColor', colors(idx,:), 'FaceAlpha', 0.55, 'EdgeColor', 'none');
    hold on;
    plot(r_grid, pdf_theory, 'k-', 'LineWidth', 1.8);
    grid on;
    xlabel('Envelope Amplitude r = |h| [-]');
    ylabel('Probability Density f_R(r)');
    title(sprintf('v = %d km/h (f_m = %.1f Hz)', v, fm));
    legend('Simulated', 'Rayleigh Theory', 'Location', 'northeast');
    xlim([0 3.2]);

    % --- Compute Normalized Autocorrelation (Core MATLAB, biased) ---
    maxNormLag = 5; % Up to fm * tau = 5
    maxLagSamp = maxNormLag * samplesPerCycle;
    acf = zeros(maxLagSamp + 1, 1);
    for lag = 0:maxLagSamp
        acf(lag + 1) = real(sum(h(1 + lag:end) .* conj(h(1:end - lag)))) / numSamples;
    end
    acf_norm = acf / acf(1);
    tau_s = (0:maxLagSamp).' / fs;
    norm_lag = fm * tau_s;

    % Subsample markers so plot stays clean
    markIdx = 1:15:length(tau_s);

    % --- Figure 2: Autocorrelation (Physical lag vs. Normalized lag) ---
    figure(fig2);
    subplot(1, 2, 1); hold on;
    plot(tau_s(markIdx)*1e3, acf_norm(markIdx), markers{idx}, ...
        'Color', colors(idx,:), 'MarkerSize', 4.5, ...
        'DisplayName', sprintf('Sim v = %d km/h', v));
    plot(tau_s*1e3, besselj(0, 2*pi*fm*tau_s), '-', ...
        'Color', colors(idx,:), 'LineWidth', 1.2, ...
        'DisplayName', sprintf('J_0 theory v = %d km/h', v));

    subplot(1, 2, 2); hold on;
    plot(norm_lag(markIdx), acf_norm(markIdx), markers{idx}, ...
        'Color', colors(idx,:), 'MarkerSize', 5, ...
        'DisplayName', sprintf('Sim v = %d km/h', v));

    % --- Compute LCR and AFD across thresholds ---
    LCR_sim = zeros(size(rho_lin));
    AFD_sim = zeros(size(rho_lin));
    for k = 1:length(rho_lin)
        R = rho_lin(k);
        crossings = sum((r(1:end-1) < R) & (r(2:end) >= R));
        LCR_sim(k) = crossings / T_sim;
        if crossings > 0
            AFD_sim(k) = (sum(r < R) / fs) / crossings;
        else
            AFD_sim(k) = NaN;
        end
    end

    LCR_thy = sqrt(2*pi) * fm .* rho_lin .* exp(-rho_lin.^2);
    AFD_thy = (exp(rho_lin.^2) - 1) ./ (sqrt(2*pi) * fm .* rho_lin);

    % --- Figure 3: LCR and AFD vs. Theory ---
    figure(fig3);
    subplot(1, 2, 1);
    semilogy(rho_dB, LCR_sim, markers{idx}, 'Color', colors(idx,:), ...
        'MarkerSize', 6, 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Sim v = %d km/h', v)); hold on;
    semilogy(rho_dB, LCR_thy, '-', 'Color', colors(idx,:), ...
        'LineWidth', 1.4, 'DisplayName', sprintf('Theory v = %d km/h', v));

    subplot(1, 2, 2);
    semilogy(rho_dB, AFD_sim, markers{idx}, 'Color', colors(idx,:), ...
        'MarkerSize', 6, 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Sim v = %d km/h', v)); hold on;
    semilogy(rho_dB, AFD_thy, '-', 'Color', colors(idx,:), ...
        'LineWidth', 1.4, 'DisplayName', sprintf('Theory v = %d km/h', v));
end

%% 4. Finalize Figure Labels, Legends & Export (300 DPI PNG)
figure(fig1);
sgtitle('Fig. 1. Rayleigh Envelope Distribution vs. Theory (f_c = 3.5 GHz)');
print(fig1, fullfile(figDir, 'P1_rayleigh_pdf.png'), '-dpng', '-r300');

figure(fig2);
subplot(1, 2, 1);
grid on; xlim([0 30]); ylim([-0.5 1.05]);
xlabel('Time Lag \tau [ms]');
ylabel('Normalized Autocorrelation \rho_{hh}(\tau)');
title('(a) Physical Time Lag (Coherence Shrinks with Speed)');
legend('Location', 'northeast', 'FontSize', 8);

subplot(1, 2, 2);
plot(norm_lag, besselj(0, 2*pi*norm_lag), 'k-', 'LineWidth', 1.6, ...
    'DisplayName', 'Theory J_0(2\pi f_m \tau)');
grid on; xlim([0 5]); ylim([-0.5 1.05]);
xlabel('Normalized Lag f_m\tau [cycles]');
ylabel('Normalized Autocorrelation \rho_{hh}(\tau)');
title('(b) Normalized Lag Collapse onto J_0(2\pi f_m\tau)');
legend('Location', 'northeast', 'FontSize', 8);
print(fig2, fullfile(figDir, 'P1_rayleigh_autocorr.png'), '-dpng', '-r300');

figure(fig3);
subplot(1, 2, 1);
grid on;
xlabel('Normalized Threshold \rho = R / R_{rms} [dB]');
ylabel('Level-Crossing Rate N_R [crossings/s]');
title('(a) Level-Crossing Rate vs. Theory');
legend('Location', 'southwest', 'FontSize', 8);

subplot(1, 2, 2);
grid on;
xlabel('Normalized Threshold \rho = R / R_{rms} [dB]');
ylabel('Average Fade Duration \tau_{avg} [s]');
title('(b) Average Fade Duration vs. Theory');
legend('Location', 'northwest', 'FontSize', 8);
print(fig3, fullfile(figDir, 'P1_rayleigh_lcr_afd.png'), '-dpng', '-r300');

fprintf('\nSaved 3 validation figures to %s\n', figDir);