% =========================================================
%  Zak-OTFS vs TDM vs FDM — Custom Delay-Doppler Channel
% =========================================================

clear; clc; close all;

%% ================= PARAMETERS =================
B = 0.96e6;
M = 8;
N = 8;
L = M * N;
T_frame = L / B;

SNR_dB = 10:2:20;
num_SNR = length(SNR_dB);
num_trials = 500;

%% ================= CHANNEL =================
channel_taps = [
    0,   0,    0;
    2,   3,   -3;
    5,  -2,   -6;
    3,   5,   -8;
    7,  -4,  -10;
    4,   6,  -12;
];

n_paths = size(channel_taps,1);
delay_taps = channel_taps(:,1);
doppler_taps = channel_taps(:,2);
power_dB = channel_taps(:,3);

power_lin = 10.^(power_dB/10);
power_lin = power_lin / sum(power_lin);

%% ================= QPSK =================
qpsk_const = [1+1j, -1+1j, -1-1j, 1-1j] / sqrt(2);

%% ================= ONLY 15 kHz =================
nup_Hz = 15e3;
nup_labels = {'\nu_p=15 kHz'};
n_nup = 1;

%% ================= MATRICES =================
F  = dftmtx(L) / sqrt(L);
Fh = F';

Z  = zeros(L, L);
Zi = zeros(L, L);
DFT_N = dftmtx(N) / sqrt(N);

for k = 1:M
    td_idx = k:M:L;
    dd_idx = k:M:L;
    Z(dd_idx, td_idx) = DFT_N;
    Zi(td_idx, dd_idx) = DFT_N';
end

P_all = zeros(L,L,1);
Pi_all = zeros(L,L,1);

pf = nup_Hz / B;
p_diag = zeros(L,1);

for k = 1:M
    for n = 1:N
        lin = (n-1)*M + k;
        p_diag(lin) = exp(1j * pi * pf * (k-1) * (n-1));
    end
end

P_all(:,:,1) = diag(p_diag);
Pi_all(:,:,1) = diag(conj(p_diag));

%% ================= BER =================
BER_tdm  = zeros(1,num_SNR);
BER_fdm  = zeros(1,num_SNR);
BER_otfs = zeros(1,num_SNR);

%% ================= SIM =================
for si = 1:num_SNR

    snr_lin = 10^(SNR_dB(si)/10);
    sigma2 = 1/snr_lin;
    noise_std = sqrt(sigma2/2);

    e_tdm=0; b_tdm=0;
    e_fdm=0; b_fdm=0;
    e_otfs=0; b_otfs=0;

    for tr = 1:num_trials

        %% Channel (DD)
        h_gain = sqrt(power_lin/2).*(randn(n_paths,1)+1j*randn(n_paths,1));

        H_dd = zeros(M,N);
        for p = 1:n_paths
            l = mod(delay_taps(p),M)+1;
            k = mod(doppler_taps(p),N)+1;
            H_dd(l,k) = H_dd(l,k) + h_gain(p);
        end

        %% Symbols
        bits_tx = randi([0 1],L,2);
        sym_idx = bits_tx(:,1)*2 + bits_tx(:,2) + 1;
        x_sym = qpsk_const(sym_idx).';

        %% Channels
        H_eff_dd = build_H_eff(H_dd,M,N);
        H_time = Zi * H_eff_dd * Z;
        H_freq = F * H_time * Fh;

        %% -------- TDM --------
        y = H_time*x_sym + noise_std*(randn(L,1)+1j*randn(L,1));
        xh = mmse_eq(H_time,y,sigma2,L);
        bh = qpsk_demod(xh,qpsk_const);

        e_tdm = e_tdm + sum(bits_tx~=bh,'all');
        b_tdm = b_tdm + L*2;

        %% -------- FDM --------
        x_td = Fh*x_sym;
        y = H_time*x_td + noise_std*(randn(L,1)+1j*randn(L,1));
        y_fd = F*y;

        xh = mmse_eq(H_freq,y_fd,sigma2,L);
        bh = qpsk_demod(xh,qpsk_const);

        e_fdm = e_fdm + sum(bits_tx~=bh,'all');
        b_fdm = b_fdm + L*2;

        %% -------- OTFS (15 kHz) --------
        P  = P_all(:,:,1);
        Pi = Pi_all(:,:,1);

        x_td = Zi*(Pi*x_sym);
        y = H_time*x_td + noise_std*(randn(L,1)+1j*randn(L,1));

        y_dd = P*(Z*y);
        H_eff = P*H_eff_dd*Pi;

        xh = mmse_eq(H_eff,y_dd,sigma2,L);
        bh = qpsk_demod(xh,qpsk_const);

        e_otfs = e_otfs + sum(bits_tx~=bh,'all');
        b_otfs = b_otfs + L*2;

    end

    BER_tdm(si)=e_tdm/b_tdm;
    BER_fdm(si)=e_fdm/b_fdm;
    BER_otfs(si)=e_otfs/b_otfs;

end

%% ================= PLOT =================
figure

semilogy(SNR_dB,BER_otfs,'-o','LineWidth',2,'Color','#0072BD','DisplayName','OTFS 15kHz')
hold on
semilogy(SNR_dB,BER_tdm,'--','LineWidth',2,'Color',[0 0.75 1],'DisplayName','TDM')
semilogy(SNR_dB,BER_fdm,':','LineWidth',2,'Color',[1 0.4 0.7],'DisplayName','FDM')

grid on
xlabel('SNR (dB)')
ylabel('BER')
title('OTFS (15 kHz) vs TDM vs FDM')

legend
ylim([1e-4 1])

%% ================= FUNCTIONS =================

function H_eff = build_H_eff(H_dd, M, N)
MN = M*N;
H_eff = zeros(MN,MN);
for i=1:MN
    X=zeros(M,N);
    [r,c]=ind2sub([M N],i);
    X(r,c)=1;
    Y=zak_twisted_conv(X,H_dd,M,N);
    H_eff(:,i)=Y(:);
end
end

function Y = zak_twisted_conv(X,H,M,N)
Y=zeros(M,N);
for l=0:M-1
for k=0:N-1
val=0;
for lp=0:M-1
for kp=0:N-1
if abs(H(lp+1,kp+1))<1e-12,continue,end
l_in=mod(l-lp,M);
k_in=mod(k-kp,N);
twist=exp(1j*2*pi*kp*l_in/N);
val=val+H(lp+1,kp+1)*X(l_in+1,k_in+1)*twist;
end
end
Y(l+1,k+1)=val;
end
end
end

function x_hat = mmse_eq(H,y,sigma2,L)
x_hat=(H'*H+sigma2*eye(L))\(H'*y);
end

function bits = qpsk_demod(x,cst)
Lx=numel(x);
dist=abs(repmat(x(:),1,4)-repmat(cst,Lx,1)).^2;
[~,idx]=min(dist,[],2);
idx=idx-1;
bits=[floor(idx/2),mod(idx,2)];
end