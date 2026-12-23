clear;
clc;
close all;
%% =========================================================
% Project 3 - Multiple Antenna Systems
% Task 1:
% SISO vs 2x2 Alamouti
%
% Task 2:
% Dominant eigenmode transmission
%% =========================================================
%% Parameters
SNR_dB = 0:2:12;
Nbits = 1e4;
Nt = 2;
Nr = 2;
%% ---------------------------------------------------------
% Load measured channel
%% ---------------------------------------------------------
data = load('LOS_8_8.mat');
% Display variables inside MAT file
disp(fieldnames(data));
names = fieldnames(data);
Hfull = data.(names{1});
disp(size(Hfull));
%% ---------------------------------------------------------
% Extract first 2 TX and first 2 RX antennas
%% ---------------------------------------------------------
% Assumption:
% Hfull dimensions are Nr x Nt x Nfreq
%
H = Hfull(1:2,1:2,:);
Nch = size(H,3);
%% ---------------------------------------------------------
% Normalize measured MIMO channel
%% ---------------------------------------------------------
average_power = mean(arrayfun(@(k) ...
norm(H(:,:,k),'fro')^2, 1:Nch));
H = H * sqrt(Nt*Nr / average_power);
%% ---------*----------------------------------*------------
% SISO channel
%% ---*----------------------------------*------------------
h_siso = squeeze(H(1,1,:));
% Normalize SISO sep*rately
h_siso = h_siso / sqrt(mean(abs(h_siso).^2));
%% BER arrays
BER_SISO = zeros(size(SNR_dB));
BER_Alamouti = zeros(size(SNR_dB));
BER_Eigenmode = zeros(size(SNR_dB));
%% ===============================*=========================
% Loop over SNR
%% ========================*================================

for ii = 1:length(SNR_dB)
    SNR = 10^(SNR_dB(ii)/10);
    noiseVariance = 1/SNR;
    errorSISO = 0;
    errorAlamouti = 0;
    errorEigen = 0;
    totalSISO = 0;
    totalAlamouti = 0;
    totalEigen = 0;
    %% Loop over measured channel realizations
    for ch = 1:Nch
        Hc = H(:,:,ch);
        hc = h_siso(ch);
        %% =================================================
        % Generate BPSK symbols
        %% =================================================
        bits = randi([0 1],Nbits,1);
        symbols = 2*bits - 1;
        %% =================================================
        % TASK 1A - SISO
        %% =================================================
        n = sqrt(noiseVariance/2) * ...
            (randn(Nbits,1) + 1j*randn(Nbits,1));
        y = hc*symbols + n;
        % Matched filter receiver
        z = conj(hc)*y;
        detected = real(z) >= 0;
        errorSISO = errorSISO + ...
            sum(detected ~= bits);
        totalSISO = totalSISO + Nbits;
        %% =================================================
        % TASK 1B - ALAMOUTI 2x2
        %% =================================================
        % Need even number of symbols
        Npairs = floor(Nbits/2);
        s1 = symbols(1:2:2*Npairs);
        s2 = symbols(2:2:2*Npairs);
        % Channel coefficients
        h11 = Hc(1,1);
        h12 = Hc(1,2);
        h21 = Hc(2,1);
        h22 = Hc(2,2);
        % -------------------------------------------------
        % Noise
        % -------------------------------------------------
        n11 = sqrt(noiseVariance/2) * ...
            (randn(Npairs,1)+1j*randn(Npairs,1));
        n12 = sqrt(noiseVariance/2) * ...
            (randn(Npairs,1)+1j*randn(Npairs,1));
        n21 = sqrt(noiseVariance/2) * ...
            (randn(Npairs,1)+1j*randn(Npairs,1));
        n22 = sqrt(noiseVariance/2) * ...
            (randn(Npairs,1)+1j*randn(Npairs,1));
        % -------------------------------------------------
        % Alamouti transmission
        %
        % Power normalization 1/sqrt(Nt)
        % ------------------------------------------------
        scale = 1/sqrt(Nt);
        % Receive antenna 1
        r11 = scale*(h11*s1 + h12*s2) + n11;
        r12 = scale*(-h11*conj(s2) ...
            + h12*conj(s1)) + n12;
        % Receive antenna 2
        r21 = scale*(h21*s1 + h22*s2) + n21;
        r22 = scale*(-h21*conj(s2) ...
            + h22*conj(s1)) + n22;
        % -------------------------------------------------
        % Alamouti combining
        % -------------------------------------------------
        s1_hat = ...
            conj(h11)*r11 + h12*conj(r12) + ...
            conj(h21)*r21 + h22*conj(r22);
        s2_hat = ...
            conj(h12)*r11 - h11*conj(r12) + ...
            conj(h22)*r21 - h21*conj(r22);
        bits1_hat = real(s1_hat) >= 0;
        bits2_hat = real(s2_hat) >= 0;
        b1 = bits(1:2:2*Npairs);
        b2 = bits(2:2:2*Npairs);
        errorAlamouti = errorAlamouti + ...
        sum(bits1_hat ~= b1) + ...
        sum(bits2_hat ~= b2);
        totalAlamouti = totalAlamouti + 2*Npairs;
        %% =================================================
        % TASK 2 - DOMINANT EIGENMODE
        %% =================================================
        [U,S,V] = svd(Hc);
        u1 = U(:,1);
        v1 = V(:,1);
        % Required normalization:
        % ||w||^2 = Nt
        w = sqrt(Nt)*v1;
        nMIMO = sqrt(noiseVariance/2) * ...
            (randn(Nr,Nbits) + 1j*randn(Nr,Nbits));
        % Received signal
        yEigen = sqrt(1/Nt) * ...
            Hc*w*symbols.' + nMIMO;
        % Receiver combining
        zEigen = u1' * yEigen;
        detectedEigen = real(zEigen).' >= 0;
        errorEigen = errorEigen + ...
            sum(detectedEigen ~= bits);
        totalEigen = totalEigen + Nbits;
    end
    %% Average BER over channel realizations
    BER_SISO(ii) = errorSISO / totalSISO;
    BER_Alamouti(ii) = ...
        errorAlamouti / totalAlamouti;
    BER_Eigenmode(ii) = ...
        errorEigen / totalEigen;
    fprintf('SNR = %2d dB | SISO = %.4e | Alamouti = %.4e | Eigen = %.4e\n',...
        SNR_dB(ii),...
        BER_SISO(ii),...
        BER_Alamouti(ii),...
        BER_Eigenmode(ii));
end
%% =========================================================
% BER Plot
%% =========================================================
figure(1);
semilogy(SNR_dB,BER_SISO,'o-','LineWidth',1.5);
hold on;
semilogy(SNR_dB,BER_Alamouti,'s-','LineWidth',1.5);
semilogy(SNR_dB,BER_Eigenmode,'d-','LineWidth',1.5);
grid on;
xlabel('SNR (dB)');
ylabel('Bit Error Rate (BER)');
title('BER Performance');
legend('SISO',...
'2x2 Alamouti',...
'Dominant Eigenmode',...
'Location','southwest');
ylim([1e-6 1]);
set(gca,'FontSize',12);

hold off;
%% =========================================================
% TASK 3
% Effect of spatial correlation on Alamouti
%% =========================================================
%clear;
%clc;
%close all;
rng(1);
%figure;
Nt = 2;
Nr = 2;
Nchannels = 10000;
Nsymbols = 1000;
Nblocks = Nsymbols/2;
r_values = 0.5:0.1:1.0;
%% ---------------------------------------------------------
% BER result matrices
%% ---------------------------------------------------------
BER_iid = zeros(size(SNR_dB));
BER_corr = zeros(length(r_values), length(SNR_dB));
%% =========================================================
% PART 1
% Pure IID Rayleigh fading channel
%
% H = Hw
%% =========================================================
fprintf('\n===============================================\n');
fprintf('IID Rayleigh channel\n');
fprintf('===============================================\n');
for iSNR = 1:length(SNR_dB)
    SNR_linear = 10^(SNR_dB(iSNR)/10);
    % Total transmit energy per channel use is normalized to 1.
    %
    % Since there are two transmit antennas in Alamouti:
    % each antenna gets a factor 1/sqrt(2).
    %
    % Complex AWGN:
    % E{|n|^2} = N0 = 1/SNR
    N0 = 1/SNR_linear;
    noiseStd = sqrt(N0/2);
    totalErrors = 0;
    totalBits = 0;
    %% Loop over independent channel realizations
    for ch = 1:Nchannels
        %% -------------------------------------------------
        % Generate 2x2 IID Rayleigh channel
        %% -------------------------------------------------
        Hw = (randn(Nr,Nt) + 1j*randn(Nr,Nt))/sqrt(2);
        H = Hw;
        %% -------------------------------------------------
        % Generate random BPSK symbols
        %% ------------------------------------------------
        bits = randi([0 1], Nsymbols, 1);
        % BPSK mapping:
        %
        % bit 0 -> -1
        % bit 1 -> +1
        symbols = 2*bits - 1;
        % Divide into pairs
        s1 = symbols(1:2:end);
        s2 = symbols(2:2:end);
        h11 = H(1,1);
        h12 = H(1,2);
        h21 = H(2,1);
        h22 = H(2,2);
        %% -------------------------------------------------
        % Generate AWGN
        %
        % Two receive antennas x two time slots
        %% -------------------------------------------------
        n11 = noiseStd * ...
            (randn(Nblocks,1) + 1j*randn(Nblocks,1));
        n12 = noiseStd * ...
            (randn(Nblocks,1) + 1j*randn(Nblocks,1));
        n21 = noiseStd * ...
            (randn(Nblocks,1) + 1j*randn(Nblocks,1));
        n22 = noiseStd * ...
            (randn(Nblocks,1) + 1j*randn(Nblocks,1));
        txScale = 1/sqrt(Nt);
        % Receive antenna 1
        y11 = txScale * ...
            (h11*s1 + h12*s2) + n11;
        y12 = txScale * ...
            (-h11*conj(s2) + h12*conj(s1)) + n12;
        % Receive antenna 2
        y21 = txScale * ...
            (h21*s1 + h22*s2) + n21;
        y22 = txScale * ...
            (-h21*conj(s2) + h22*conj(s1)) + n22;
        %% -------------------------------------------------
        % ALAMOUTI COMBINING
        %% -------------------------------------------------
        z1 = conj(h11)*y11 ...
            + h12*conj(y12) ...
            + conj(h21)*y21 ...
            + h22*conj(y22);
        z2 = conj(h12)*y11 ...
            - h11*conj(y12) ...
            + conj(h22)*y21 ...
            - h21*conj(y22);
        %% -------------------------------------------------
        % BPSK decisions
        %% -------------------------------------------------
        bits1_hat = real(z1) >= 0;
        bits2_hat = real(z2) >= 0;
        %% Original bits
        bits1 = bits(1:2:end);
        bits2 = bits(2:2:end);
        %% Count the bit errors
        totalErrors = totalErrors ...
            + sum(bits1_hat ~= bits1) ...
            + sum(bits2_hat ~= bits2);
        totalBits = totalBits + Nsymbols;
    end
    %% BER
    BER_iid(iSNR) = totalErrors/totalBits;
    fprintf('SNR = %2d dB BER = %.6e\n', ...
        SNR_dB(iSNR), BER_iid(iSNR));
end
% PART 2
% Spatially correlated Kronecker channel
%% =========================================================
for ir = 1:length(r_values)
    r = r_values(ir);
    fprintf('\n===============================================\n');
    fprintf('Correlation coefficient r = %.1f\n', r);
    fprintf('===============================================\n');
    %% -----------------------------------------------------
    % Transmit and receive correlation matrices
    %% -----------------------------------------------------
    RT = [1 r;r 1];
    RR = [1 r;r 1];
    [VR,DR] = eig(RR);
    RR_half = VR * diag(sqrt(max(real(diag(DR)),0))) * VR';
    [VT,DT] = eig(RT);
    RT_half = VT * diag(sqrt(max(real(diag(DT)),0))) * VT';
    %% Loop over SNR
    for iSNR = 1:length(SNR_dB)
        SNR_linear = 10^(SNR_dB(iSNR)/10);
        N0 = 1/SNR_linear;
        noiseStd = sqrt(N0/2);
        totalErrors = 0;
        totalBits = 0;
        %% -------------------------------------------------
        % Independent channel realizations
        %% -------------------------------------------------
        for ch = 1:Nchannels
            %% =============================================
            % Step 1:
            % Generate IID Rayleigh channel
            %% =============================================
            Hw = (randn(Nr,Nt) + ...
            1j*randn(Nr,Nt))/sqrt(2);
            % Step 2:
            % Kronecker correlated channel
            %
            % H = RR^(1/2) Hw RT^(1/2)
            %% =============================================
            H = RR_half * Hw * RT_half;
            %% =============================================
            % Step 3:
            % Generate BPSK information bits
            %% =============================================
            bits = randi([0 1], Nsymbols, 1);
            symbols = 2*bits - 1;
            % Pair the symbols for Alamouti encoding
            s1 = symbols(1:2:end);
            s2 = symbols(2:2:end);
            %% =============================================
            % Step 4:
            % Extract channel coefficients
            %% =============================================
            h11 = H(1,1);
            h12 = H(1,2);
            h21 = H(2,1);
            h22 = H(2,2);
            %% =============================================
            % Step 5:
            % Generate independent complex AWGN
            %% =============================================
            n11 = noiseStd * ...
                (randn(Nblocks,1) + ...
                1j*randn(Nblocks,1));
            n12 = noiseStd * ...
                (randn(Nblocks,1) + ...
                1j*randn(Nblocks,1));
            n21 = noiseStd * ...
                (randn(Nblocks,1) + ...
                1j*randn(Nblocks,1));
            n22 = noiseStd * ...
                (randn(Nblocks,1) + ...
                1j*randn(Nblocks,1));
            %% =============================================
            % Step 6:
            % Alamouti transmission
            %% =============================================
            txScale = 1/sqrt(Nt);
            % ---------- Time slot 1 ----------
            %
            % TX1 -> s1
            % TX2 -> s2
            y11 = txScale*(h11*s1 + h12*s2) + n11;
            y21 = txScale*(h21*s1 + h22*s2) + n21;
            % ---------- Time slot 2 ----------
            %
            % TX1 -> -s2*
            % TX2 -> s1*
            y12 = txScale*(-h11*conj(s2) ...
                + h12*conj(s1)) + n12;
            y22 = txScale*(-h21*conj(s2) ...
                + h22*conj(s1)) + n22;
            %% =============================================
            % Step 7:
            % Alamouti receiver combining
            %% =============================================
            z1 = conj(h11)*y11 ...
                + h12*conj(y12) ...
                + conj(h21)*y21 ...
                + h22*conj(y22);
            z2 = conj(h12)*y11 ...
                - h11*conj(y12) ...
                + conj(h22)*y21 ...
                - h21*conj(y22);
            %% =============================================
            % Step 8:
            % Detect BPSK symbols
            %% =============================================
            bits1_hat = real(z1) >= 0;
            bits2_hat = real(z2) >= 0;
            %% =============================================
            % Step 9:
            % Original bits
            %% =============================================
            bits1 = bits(1:2:end);
            bits2 = bits(2:2:end);
            %% =============================================
            % Step 10:
            % Count errors
            %% =============================================
            errors1 = sum(bits1_hat ~= bits1);
            errors2 = sum(bits2_hat ~= bits2);
            totalErrors = totalErrors ...
                + errors1 + errors2;
            totalBits = totalBits + Nsymbols;
        end
        BER_corr(ir,iSNR) = ...
            totalErrors/totalBits;
        fprintf('SNR = %2d dB BER = %.6e\n', ...
            SNR_dB(iSNR), ...
            BER_corr(ir,iSNR));
    end
end
figure(2);

% Plot IID Rayleigh first
semilogy(SNR_dB, BER_iid, 'ko-', ...
    'LineWidth', 1.5, ...
    'MarkerSize', 6);

hold on;
plotStyles = {'bs-', ...
    'rd-', ...
    'g^-', ...
    'mv-', ...
    'c>-', ...
    'p-'};

for ir = 1:length(r_values)
    semilogy(SNR_dB, ...
    BER_corr(ir,:), ...
    plotStyles{ir}, ...
    'LineWidth',1.5, ...
    'MarkerSize',6);
end
grid on;
grid minor;
xlabel('SNR (dB)');
ylabel('Bit Error Rate (BER)');
title('Influence of Spatial Correlation on 2x2 Alamouti');
legend('IID Rayleigh', ...
'r = 0.5', ...
'r = 0.6', ...
'r = 0.7', ...
'r = 0.8', ...
'r = 0.9', ...
'r = 1.0', ...
'Location','southwest');
ylim([1e-6 1]);
set(gca,'FontSize',12);
%% =========================================================
% Display BER results as a table
%% =========================================================
fprintf('\n\n================ BER RESULTS ================\n');
fprintf('\nSNR(dB)\t IID');
for ir = 1:length(r_values)
    fprintf('\t r=%.1f',r_values(ir));
end
fprintf('\n');
for iSNR = 1:length(SNR_dB)
    fprintf('%d\t %.3e', ...
    SNR_dB(iSNR), ...
    BER_iid(iSNR));
    for ir = 1:length(r_values)
        fprintf('\t %.3e', ...
            BER_corr(ir,iSNR));
    end
    fprintf('\n');
end