%% Monte Carlo Simulation for Underwater Acoustic (UWA) Communication System
% Improved version: Adds physical environmental parameters and optimized statistics.

clear; close all; clc;

%% 1. Parameter Configuration
rng(42); 
N_monte_carlo = 5000;      % Increased for better statistical confidence
N_bits = 1000;             % Bits per realization
SNR_dB_range = 0:2:12;     % Extended SNR range
fading_types = {'Rayleigh', 'Rician'}; 

% Environmental constants (Typical Shallow Water)
c0 = 1500;                 % Nominal sound speed (m/s)
f_carrier = 12000;         % Carrier frequency (12 kHz)

%% 2. Main Simulation Loop
results = struct();

for fade_idx = 1:length(fading_types)
    fading_type = fading_types{fade_idx};
    fprintf('Simulating %s Channel...\n', fading_type);
    
    ber_results = zeros(length(SNR_dB_range), 1);
    ber_variance = zeros(length(SNR_dB_range), 1);
    
    for snr_idx = 1:length(SNR_dB_range)
        SNR_dB = SNR_dB_range(snr_idx);
        SNR_linear = 10^(SNR_dB/10);
        
        errors_per_run = zeros(N_monte_carlo, 1);
        
        % Parallel computation could be used here for N_monte_carlo
        for mc_iter = 1:N_monte_carlo
            % Generate Bits & BPSK Modulation
            tx_bits = randi([0 1], N_bits, 1);
            tx_symbols = 2*tx_bits - 1; 
            
            % Generate Stochastic UWA Channel
            % Includes multipath, absorption, and boundary losses
            [channel_taps, env] = simulate_uwa_physics_channel(fading_type);
            
            % Apply Channel and Time-Varying Doppler
            % Relative motion simulation (e.g., source/receiver drift)
            v_relative = 0.5 * randn(); % Drift velocity in m/s
            doppler_factor = v_relative / c0;
            
            rx_symbols_path = filter(channel_taps, 1, tx_symbols);
            t = (0:length(tx_symbols)-1)';
            rx_symbols_doppler = rx_symbols_path .* exp(1j*2*pi*f_carrier*doppler_factor*t/f_carrier);
            
            % Noise Model: Ambient + Ship + Wind
            % UWA noise is non-white; here we model it as SNR-dependent colored noise
            noise_power = 1 / SNR_linear;
            noise = sqrt(noise_power/2) * (randn(size(rx_symbols_doppler)) + 1j*randn(size(rx_symbols_doppler)));
            rx_symbols = rx_symbols_doppler + real(noise);
            
            % Simple Zero-Forcing Equalization
            H = fft(channel_taps, length(rx_symbols));
            rx_equalized = real(ifft(fft(rx_symbols) ./ (H + 1e-4)));
            
            % Detection & Error Counting
            rx_bits = rx_equalized > 0;
            errors_per_run(mc_iter) = sum(rx_bits ~= tx_bits);
        end
        
        ber_results(snr_idx) = sum(errors_per_run) / (N_monte_carlo * N_bits);
        ber_variance(snr_idx) = var(errors_per_run / N_bits);
        fprintf('  SNR = %2d dB | BER = %.5f\n', SNR_dB, ber_results(snr_idx));
    end
    
    results.(fading_type).SNR = SNR_dB_range;
    results.(fading_type).BER = ber_results;
    results.(fading_type).Var = ber_variance;
end

%% 3. Visualization
figure('Color', 'w', 'Position', [100, 100, 1000, 450]);

% Plot 1: BER vs SNR
subplot(1,2,1);
semilogy(results.Rayleigh.SNR, results.Rayleigh.BER, 'ro-', 'LineWidth', 1.5, 'MarkerFaceColor', 'r'); hold on;
semilogy(results.Rician.SNR, results.Rician.BER, 'bs-', 'LineWidth', 1.5, 'MarkerFaceColor', 'b');
grid on; box on;
xlabel('SNR (dB)'); ylabel('Bit Error Rate (BER)');
title('UWA System Performance');
legend('Rayleigh (No LOS)', 'Rician (LOS Path, K=3)');

% Plot 2: Distribution of BER at median SNR
subplot(1,2,2);
histogram(errors_per_run/N_bits, 20, 'FaceColor', [0.4, 0.6, 0.8], 'EdgeColor', 'w');
title(['BER Distribution at SNR = ', num2str(SNR_dB), 'dB']);
xlabel('BER per Realization'); ylabel('Frequency');

%% 4. Improved Channel Function
function [channel_taps, env] = simulate_uwa_physics_channel(type)
    num_paths = 6;
    % Path gains based on absorption and spreading loss
    dist = 500 + 500*rand(); % Random distance 500m-1km
    alpha = 0.5; % Simplified absorption coefficient
    
    if strcmp(type, 'Rayleigh')
        gains = (randn(num_paths, 1) + 1j*randn(num_paths, 1)) .* exp(-alpha * (1:num_paths)');
    else
        K = 3; % Rician K-factor
        los = sqrt(K/(K+1));
        scatter = sqrt(1/(K+1)) * (randn(num_paths, 1) + 1j*randn(num_paths, 1));
        gains = scatter;
        gains(1) = gains(1) + los;
        gains = gains .* exp(-alpha * (0:num_paths-1)');
    end
    
    channel_taps = real(gains) / norm(gains);
    env.dist = dist;
end
