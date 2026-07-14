clc; clear; close all;

%% ================= PARAMETERS =================
M = 16; N = 16;
MN = M*N;
SNR_dB = 0:1:15;
numFrames = 200;

BER_int = zeros(size(SNR_dB));
BER_frac = zeros(size(SNR_dB));

%% ================= TRUE TARGET =================
true_delay = 10;
true_doppler = 12;
frac_delay = true_delay + 0.5;
frac_doppler = true_doppler + 0.5;
h = 1;

%% ================= CHANNELS =================
H_int = zeros(M,N);
H_int(true_delay+1, true_doppler+1) = h;

H_frac = build_FDD_channel(M,N,frac_delay,frac_doppler,h);

%% ================= EFFECTIVE CHANNEL =================
fprintf('Building effective channel matrices...\n');
H_eff_int = build_H_eff(H_int,M,N);
H_eff_frac = build_H_eff(H_frac,M,N);

%% ================= SNR LOOP =================
for s = 1:length(SNR_dB)
    snr = SNR_dB(s);
    noise_var = 1/(10^(snr/10));
    
    err_i = 0; err_f = 0;
    total_bits = 0;
    
    % MMSE equalizer (precompute per SNR)
    W_i = (H_eff_int'*H_eff_int + noise_var*eye(MN)) \ H_eff_int';
    W_f = (H_eff_frac'*H_eff_frac + noise_var*eye(MN)) \ H_eff_frac';
    
    for frame = 1:numFrames
        
        %% ===== QPSK =====
        bits = randi([0 1], 2*MN, 1);
        sym = (2*bits(1:2:end)-1 + 1j*(2*bits(2:2:end)-1))/sqrt(2);
        X = reshape(sym, M, N);
        
        %% ===== INTEGER =====
        Y = zak_twisted_conv(X,H_int,M,N);
        Y = Y + sqrt(noise_var/2)*(randn(M,N)+1j*randn(M,N));
        x_hat = reshape(W_i * Y(:), M, N);
        bits_hat = qpsk_demap(x_hat);
        err_i = err_i + sum(bits~=bits_hat);
        
        %% ===== FRACTIONAL =====
        Y = zak_twisted_conv(X,H_frac,M,N);
        Y = Y + sqrt(noise_var/2)*(randn(M,N)+1j*randn(M,N));
        x_hat = reshape(W_f * Y(:), M, N);
        bits_hat = qpsk_demap(x_hat);
        err_f = err_f + sum(bits~=bits_hat);
        
        total_bits = total_bits + length(bits);
    end
    
    BER_int(s) = err_i/total_bits;
    BER_frac(s) = err_f/total_bits;
    
    fprintf('SNR=%2d dB | BER_INT=%.4e | BER_FRAC=%.4e | Penalty=%.2f dB\n', ...
        snr, BER_int(s), BER_frac(s), ...
        10*log10(BER_frac(s)/max(BER_int(s),1e-6)));
end

%% ================= PLOT =================
figure;
semilogy(SNR_dB, BER_int,'o-','LineWidth',2,'DisplayName','Integer DD'); 
hold on;
semilogy(SNR_dB, BER_frac,'s--','LineWidth',2,'DisplayName','Fractional DD');
grid on;
legend('Location','southwest');
xlabel('SNR (dB)');
ylabel('BER');
title('Zak-OTFS: Integer vs Fractional Delay-Doppler');
ylim([1e-5 1]);

%% ================= FUNCTIONS =================

function H = build_FDD_channel(M,N,delay,doppler,gain)
    % Builds fractional DD channel using sinc×Dirichlet spreading
    H = zeros(M,N);
    
    for l=0:M-1
        for k=0:N-1
            % Distance from fractional tap
            dl = l - delay;
            dk = k - doppler;
            
            % Wrap to nearest distance in periodic domain
            if dl > M/2, dl = dl - M; end
            if dl < -M/2, dl = dl + M; end
            if dk > N/2, dk = dk - N; end
            if dk < -N/2, dk = dk + N; end
            
            % Delay: sinc spreading, Doppler: Dirichlet spreading
            H(l+1,k+1) = gain * sinc(dl) * dirichlet_kernel(dk,N);
        end
    end
    
    % Normalize to preserve energy (|H|_F = |gain|)
    total_energy = sum(abs(H(:)).^2);
    if total_energy > 1e-12
        H = H / sqrt(total_energy);
    end
end

function d = dirichlet_kernel(x,N)
    % Dirichlet kernel: D_N(x) = sin(πx) / (N·sin(πx/N))
    if abs(x) < 1e-8
        d = 1;  % Limit as x→0
    else
        num = sin(pi*x);
        den = N*sin(pi*x/N);
        if abs(den) < 1e-10
            % L'Hopital for integer multiples of N
            d = cos(pi*x)/cos(pi*x/N);
            if isnan(d), d = 1; end
        else
            d = num/den;
        end
    end
end

function Y = zak_twisted_conv(X,H,M,N)
    % Zak-OTFS twisted convolution in DD domain
    % Y[l,k] = Σ H[lp,kp] X[l-lp,k-kp] exp(j2π kp(l-lp)/N)
    
    Y = zeros(M,N);
    
    for l=0:M-1
        for k=0:N-1
            val=0;
            for lp=0:M-1
                for kp=0:N-1
                    if abs(H(lp+1,kp+1))<1e-10, continue; end
                    
                    l_in=mod(l-lp,M);
                    k_in=mod(k-kp,N);
                    
                    % FIXED: Twist phase for Zak-OTFS
                    twist=exp(1j*2*pi*kp*l_in/N);
                    val = val + H(lp+1,kp+1)*X(l_in+1,k_in+1)*twist;
                end
            end
            Y(l+1,k+1)=val;
        end
    end
end

function H_eff = build_H_eff(H,M,N)
    % Build effective MN×MN channel matrix
    % Each column: response to impulse at one DD bin
    MN=M*N;
    H_eff=zeros(MN,MN);
    
    for i=1:MN
        X=zeros(M,N);
        [r,c] = ind2sub([M N], i);
        X(r,c) = 1;
        Y=zak_twisted_conv(X,H,M,N);
        H_eff(:,i)=Y(:);  % Column = vectorized output
    end
end

function bits=qpsk_demap(X)
    % Hard decision QPSK demapping
    x=X(:);
    bits=zeros(2*length(x),1);
    bits(1:2:end)=real(x)>0;  % I-bit
    bits(2:2:end)=imag(x)>0;  % Q-bit
end