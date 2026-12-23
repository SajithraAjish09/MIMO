%% Project 4 Task 1: Spatial Multiplexing Receivers (ZF, MMSE, ML)
load('LOS_8_8.mat'); 
H_sub = H(1:2, 1:2, :); 
[Mr, Mt, N_freq] = size(H_sub);
norm_sum = 0;
for n = 1:N_freq
    norm_sum = norm_sum + norm(H_sub(:,:,n), 'fro')^2; 
end
alpha = sqrt(1 / (N_freq * Mr * Mt) * norm_sum);
H_norm = H_sub / alpha;

SNRs_dB = 0:5:40; 
N_symbols = 5000;
BER_ZF = zeros(length(SNRs_dB), 1);
BER_MMSE = zeros(length(SNRs_dB), 1);
BER_ML = zeros(length(SNRs_dB), 1);

% ML receiver 2x2 BPSK 4 combo
X_cand = (1/sqrt(2)) * [ 1,  1, -1, -1; 
                         1, -1,  1, -1 ];

for i_snr = 1:length(SNRs_dB)
    snr_linear = 10^(SNRs_dB(i_snr)/10);
    noise_var = 1 / snr_linear; 
    
    err_zf = 0;
    err_mmse = 0;
    err_ml = 0;
    
    for i_ch = 1:N_freq
        H = H_norm(:, :, i_ch);
        
        s_data = 2 * randi([0 1], 2, N_symbols) - 1; 
        x_tx = (1/sqrt(2)) * s_data; % norm
        
        n = sqrt(noise_var/2) * (randn(2, N_symbols) + 1i * randn(2, N_symbols));
        y = H * x_tx + n;
        
        % -------------------- (A) ZF Receiver --------------------
        W_ZF = inv(H' * H) * H'; 
        x_hat_zf = W_ZF * y;
        s_hat_zf = sign(real(x_hat_zf)); 
        err_zf = err_zf + sum(sum(s_hat_zf ~= s_data));
        
        % -------------------- (B) MMSE Receiver --------------------
        % signal variance sigma_x^2 = 1/2, noise var sigma_n^2 = noise_var
        % sigma_n^2 / sigma_x^2 = noise_var / 0.5 = 2 * noise_var
        W_MMSE = inv(H' * H + (2 * noise_var) * eye(2)) * H';
        x_hat_mmse = W_MMSE * y;
        s_hat_mmse = sign(real(x_hat_mmse));
        err_mmse = err_mmse + sum(sum(s_hat_mmse ~= s_data));
        
        % -------------------- (C) ML Receiver --------------------
        Y_cand = H * X_cand; 
        y_3D = reshape(y, 2, 1, N_symbols);  % 2*N_symbol->3D
        Y_cand_3D = reshape(Y_cand, 2, 4, 1); 
        diff_matrix = y_3D - Y_cand_3D; % auto expansion 2*4*N_symbols
        distances_3D = sum(abs(diff_matrix).^2, 1);  
        [~, min_idx_3D] = min(distances_3D, [], 2); % 1x1xN_symbols
        min_idx = squeeze(min_idx_3D); % length: N_symbols
        s_hat_ml = X_cand(:, min_idx) * sqrt(2);
        err_ml = err_ml + sum(sum(s_hat_ml ~= s_data));
    end
    
    total_bits = N_freq * N_symbols * 2; % bpsk 2 bits
    BER_ZF(i_snr) = err_zf / total_bits;
    BER_MMSE(i_snr) = err_mmse / total_bits;
    BER_ML(i_snr) = err_ml / total_bits;
    
    fprintf('SNR = %2d dB | ZF: %.2e | MMSE: %.2e | ML: %.2e\n', ...
             SNRs_dB(i_snr), BER_ZF(i_snr), BER_MMSE(i_snr), BER_ML(i_snr));
end

figure('Position', [150, 150, 750, 550]);
semilogy(SNRs_dB, BER_ZF, '-bo', 'LineWidth', 1.5, 'MarkerSize', 7, 'MarkerFaceColor', 'b');
hold on; grid on;
semilogy(SNRs_dB, BER_MMSE, '-rs', 'LineWidth', 1.5, 'MarkerSize', 7, 'MarkerFaceColor', 'r');
semilogy(SNRs_dB, BER_ML, '-g^', 'LineWidth', 1.5, 'MarkerSize', 7, 'MarkerFaceColor', 'g');

xlabel('SNR (dB)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Bit Error Rate (BER)', 'FontSize', 12, 'FontWeight', 'bold');
title('MIMO Spatial Multiplexing Receivers', 'FontSize', 14);
legend('Zero-Forcing (ZF)', 'MMSE', 'Maximum Likelihood (ML)', 'Location', 'southwest');
set(gca, 'FontSize', 11);

%% task 2 Antenna Selection with Alamouti
SNRs_dB = 0:2:20;
SNR_lin = 10.^(SNRs_dB/10);
N_ch = 100000;

SER_2x2_Alamouti = zeros(length(SNRs_dB), 1);
SER_4x2_Selection = zeros(length(SNRs_dB), 1);

% i.i.d. Rayleigh 2 rx 4 tx
H_w = (randn(2, 4, N_ch) + 1i * randn(2, 4, N_ch)) / sqrt(2);

% 1. Baseline (2x2)
norm_2x2 = sum(sum(abs(H_w(:, 1:2, :)).^2, 1), 2); 
norm_2x2 = squeeze(norm_2x2)'; % row vec 1 x N_ch 

% 2. Antenna Selection C(4,2)=6
combinations = nchoosek(1:4, 2);
norm_4x2_all = zeros(6, N_ch);
for c = 1:6
    cols = combinations(c, :);
    norm_4x2_all(c, :) = squeeze(sum(sum(abs(H_w(:, cols, :)).^2, 1), 2))';
end
norm_4x2_max = max(norm_4x2_all, [], 1); % choose the maximum in 6 cases
for i_snr = 1:length(SNRs_dB)
    snr = SNR_lin(i_snr);

    % Alamouti theoretical SER Q(sqrt(SNR * ||H||_F^2))
    SER_2x2_Alamouti(i_snr) = mean(qfunc(sqrt(snr * norm_2x2)));
    SER_4x2_Selection(i_snr) = mean(qfunc(sqrt(snr * norm_4x2_max)));
end

figure('Position', [200, 200, 700, 500]);
semilogy(SNRs_dB, SER_2x2_Alamouti, '-bo', 'LineWidth', 1.5, 'MarkerSize', 7);
hold on; grid on;
semilogy(SNRs_dB, SER_4x2_Selection, '-rs', 'LineWidth', 1.5, 'MarkerSize', 7);

xlabel('SNR (dB)', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Symbol Error Rate (SER)', 'FontSize', 12, 'FontWeight', 'bold');
title('Alamouti with Transmit Antenna Selection', 'FontSize', 14);
legend('MT = 2, MR = 2 (No Selection)', 'MT = 4, MR = 2 (Antenna Selection)', 'Location', 'southwest', 'FontSize', 11);
set(gca, 'FontSize', 11);
