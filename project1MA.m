%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% EITN10 Multiple Antenna Systems
% Project 1
%
% Complete MATLAB Program
%
% Tasks:
% 1. Measured LOS 8x8 channel
% 2. Channel normalization
% 3. Ergodic capacity (Unknown CSI)
% 4. Ergodic capacity (Known CSI using Water Filling)
% 5. IID Rayleigh capacities
% 6. CDF of 2x2 MIMO
% 7. 1% and 10% outage capacities
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear;
clc;
close all;
%% =======================================================================
% PART 1 : MEASURED CHANNEL
% ========================================================================
SNRdB = 0:25;
Mlist = [1 2 4 8];
fprintf('Loading measured channel...\n');

load('LOS_8_8.mat');
whos
size(H)

% If your variable is not H,
% rename accordingly:
%H = patch_mono;

Nfreq = size(H,3);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% CHANNEL NORMALIZATION
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

power_sum = 0;

for n = 1:Nfreq
    power_sum = power_sum + norm(H(:,:,n),'fro')^2;
end

normalization_factor = sqrt(power_sum/(Nfreq*8*8));

Hnorm = zeros(size(H));

for n = 1:Nfreq
    Hnorm(:,:,n) = H(:,:,n)/normalization_factor;
end

fprintf('Channel normalized.\n');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% ERGODIC CAPACITIES

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

CapUnknown = zeros(length(Mlist),length(SNRdB));

CapKnown = zeros(length(Mlist),length(SNRdB));

for mm = 1:length(Mlist)
    M = Mlist(mm);
    fprintf('\nProcessing %d x %d MIMO\n',M,M);
    for s = 1:length(SNRdB)
        rho = 10^(SNRdB(s)/10);
        CapacityUnknown = zeros(Nfreq,1);
        CapacityKnown = zeros(Nfreq,1);
        for n = 1:Nfreq
            Hm = Hnorm(1:M,1:M,n);
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % UNKNOWN CSI AT TRANSMITTER
            % Equal power allocation
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            CapacityUnknown(n) = real(log2(det( ...
                eye(M) + (rho/M)*(Hm*Hm') )));
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            % KNOWN CSI AT TRANSMITTER
            % Water filling
            %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
            lambda = eig(Hm*Hm');
            lambda = real(lambda);
            lambda = lambda(lambda>1e-12);
            if isempty(lambda)
                CapacityKnown(n) = 0;
            else
                level = M./(rho*lambda);
                gamma = waterfill2(level,M);
                C = 0;
                for k = 1:length(lambda)
                    C = C + log2( ...
                        1 + (rho/M)*gamma(k)*lambda(k));
                end
                CapacityKnown(n) = real(C);
            end
        end
        CapUnknown(mm,s) = mean(CapacityUnknown);
        CapKnown(mm,s) = mean(CapacityKnown);
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% PLOT ERGODIC CAPACITY

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

figure;
for k = 1:length(Mlist)
subplot(2,2,k)
plot(SNRdB,CapUnknown(k,:),'-bo','LineWidth',2);
hold on;
plot(SNRdB,CapKnown(k,:),'--rs','LineWidth',2);
grid on;
xlabel('SNR (dB)');
ylabel('Capacity (bits/s/Hz)');
title(sprintf('%d x %d MIMO',Mlist(k),Mlist(k)));
legend('Unknown CSI','Known CSI',...
    'Location','northwest');
end
sgtitle('Measured LOS Channel Capacity');

%% =======================================================================

% PART 2 : IID RAYLEIGH CHANNEL

% =======================================================================

fprintf('\nGenerating IID Rayleigh Channels...\n');

Nreal = 10000;
configs = [
    1 1 % SISO
    2 1 % MISO
    1 2 % SIMO
    2 2 % MIMO
    4 4 % MIMO
    ];
numConfig = size(configs,1);
ErgodicCap = zeros(numConfig,length(SNRdB));
Out1 = zeros(numConfig,length(SNRdB));
Out10 = zeros(numConfig,length(SNRdB));
for c = 1:numConfig
    MT = configs(c,1);
    MR = configs(c,2);
    fprintf('Configuration %d x %d\n',MR,MT);
    Hray = (randn(MR,MT,Nreal) + ...
        1i*randn(MR,MT,Nreal))/sqrt(2);
    for s = 1:length(SNRdB)
        rho = 10^(SNRdB(s)/10);
        Capacity = zeros(Nreal,1);
        for n = 1:Nreal
            Htemp = Hray(:,:,n);
            Capacity(n) = real(log2(det( ...
                eye(MR) + ...
                (rho/MT)*(Htemp*Htemp') )));
        end
        ErgodicCap(c,s) = mean(Capacity);
        CapacitySorted = sort(Capacity);
        Out1(c,s) = ...
            CapacitySorted(max(1,round(0.01*Nreal)));
        Out10(c,s) = ...
            CapacitySorted(max(1,round(0.10*Nreal)));
    end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% ERGODIC CAPACITY PLOT

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
figure;
plot(SNRdB,ErgodicCap(1,:),'LineWidth',2);
hold on;
plot(SNRdB,ErgodicCap(2,:),'LineWidth',2);
plot(SNRdB,ErgodicCap(3,:),'LineWidth',2);
plot(SNRdB,ErgodicCap(4,:),'LineWidth',2);
plot(SNRdB,ErgodicCap(5,:),'LineWidth',2);
grid on;
xlabel('SNR (dB)');
ylabel('Capacity (bits/s/Hz)');

title('Ergodic Capacity of IID Rayleigh Channels');
legend('SISO',...
    'MISO',...
    'SIMO',...
    '2x2 MIMO',...
    '4x4 MIMO',...
    'Location','northwest');
%% =======================================================================

% PART 3 : CDF OF 2x2 MIMO CAPACITY
% =======================================================================
fprintf('\nGenerating CDF plot...\n');
Ncdf = 10000;
SNR_CDF = 10;
rho = 10^(SNR_CDF/10);
Hcdf = (randn(2,2,Ncdf) + ...
    1i*randn(2,2,Ncdf))/sqrt(2);
CapacityCDF = zeros(Ncdf,1);
for n = 1:Ncdf
    Htemp = Hcdf(:,:,n);
    CapacityCDF(n) = real(log2(det( ...
        eye(2) + ...
        rho/2*(Htemp*Htemp') )));
end
figure;
CapacitySorted = sort(CapacityCDF);
CDFvalues = (1:Ncdf)'/Ncdf;
plot(CapacitySorted,CDFvalues,'b','LineWidth',2);
grid on;
xlabel('Capacity (bits/s/Hz)');
ylabel('CDF');
title('CDF of 2x2 MIMO Capacity');
ErgodicCapacity = mean(CapacityCDF);
index1 = max(1,ceil(0.01*Ncdf));
index10 = max(1,ceil(0.10*Ncdf));
Outage1 = CapacitySorted(index1);
Outage10 = CapacitySorted(index10);
hold on;
xline(ErgodicCapacity,...
    'r',...
    'LineWidth',2);
xline(Outage1,...
    'g',...
    'LineWidth',2);
xline(Outage10,...
    'k',...
    'LineWidth',2);
legend('CDF',...
    'Ergodic Capacity',...
    '1% Outage',...
    '10% Outage');
fprintf('\n');
fprintf('2x2 MIMO at %d dB\n',SNR_CDF);
fprintf('Ergodic Capacity = %.4f bits/s/Hz\n',ErgodicCapacity);
fprintf('1%% Outage Capacity = %.4f bits/s/Hz\n',Outage1);
fprintf('10%% Outage Capacity = %.4f bits/s/Hz\n',Outage10);
%% =======================================================================
% PART 4 : OUTAGE CAPACITY PLOT
% =======================================================================
figure;
subplot(1,2,1);
plot(SNRdB,Out1(1,:),'LineWidth',2);
hold on;
plot(SNRdB,Out1(2,:),'LineWidth',2);
plot(SNRdB,Out1(3,:),'LineWidth',2);
plot(SNRdB,Out1(4,:),'LineWidth',2);
plot(SNRdB,Out1(5,:),'LineWidth',2);
grid on;
title('1% Outage Capacity');
xlabel('SNR (dB)');
ylabel('Capacity (bits/s/Hz)');
legend('SISO','MISO','SIMO','2x2','4x4');
subplot(1,2,2);
plot(SNRdB,Out10(1,:),'LineWidth',2);
hold on;
plot(SNRdB,Out10(2,:),'LineWidth',2);
plot(SNRdB,Out10(3,:),'LineWidth',2);
plot(SNRdB,Out10(4,:),'LineWidth',2);
plot(SNRdB,Out10(5,:),'LineWidth',2);
grid on;
title('10% Outage Capacity');
xlabel('SNR (dB)');
ylabel('Capacity (bits/s/Hz)');
legend('SISO','MISO','SIMO','2x2','4x4');
fprintf('\nProject completed successfully.\n');
%% =======================================================================
% WATER FILLING FUNCTION
% =======================================================================
function gamma_out = waterfill2(level,lim)
r = length(level);
if level(end) < level(1)
    level = flipud(level);
end
p = 1;
mu = lim/(r-p+1)*(1 + sum(level(1:r-p+1))/lim);
gamma = mu - level;
gamma2 = gamma;
while any(gamma2 < 0)
    p = p + 1;
    mu = lim/(r-p+1) * ...
    (1 + sum(level(1:r-p+1))/lim);
    gamma = mu - level;
    gamma2 = gamma(1:r-p+1);
end
gamma_out = flipud(max(gamma,0));
end