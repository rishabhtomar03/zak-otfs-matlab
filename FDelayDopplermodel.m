%% Exact energy bleed ratios for fractional delay and Doppler
clear; clc; close all;

M = 16;   % delay bins
N = 16;   % Doppler bins

% --- Define one fractional path ---
tau = 3.5;    % fractional delay
nu  = 4.5;    % fractional Doppler
h   = 1.0;    % unit gain

%% =========================================================
%  1. DELAY SPREADING — sinc
%% =========================================================
m_bins     = 0:M-1;
sinc_vals  = sinc(m_bins - tau);          % amplitude at each delay bin
E_delay    = (sinc_vals).^2;              % energy
E_delay_pct = 100 * E_delay / sum(E_delay); % percentage

fprintf('=== DELAY SPREADING (tau = %.1f) ===\n', tau);
fprintf('%-8s %-12s %-12s %-12s\n', 'Bin', 'Distance', 'Amplitude', 'Energy %');
fprintf('%s\n', repmat('-',1,48));
for m = 0:M-1
    fprintf('%-8d %-12.4f %-12.4f %-12.2f\n', ...
        m, m-tau, sinc_vals(m+1), E_delay_pct(m+1));
end
fprintf('Total energy: %.4f (should = 1.0)\n\n', sum(E_delay));

%% =========================================================
%  2. DOPPLER SPREADING — Dirichlet kernel
%% =========================================================
n_bins   = 0:N-1;
E_doppler = zeros(1, N);
D_vals    = zeros(1, N);

for n = 0:N-1
    x = n - nu;
    if abs(sin(pi*x/N)) < 1e-10
        D_vals(n+1) = 1;
    else
        D_vals(n+1) = abs(sin(pi*x) / (N * sin(pi*x/N)));
    end
    E_doppler(n+1) = D_vals(n+1)^2;
end
E_doppler_pct = 100 * E_doppler / sum(E_doppler);

fprintf('=== DOPPLER SPREADING (nu = %.1f, N = %d) ===\n', nu, N);
fprintf('%-8s %-12s %-12s %-12s\n', 'Bin', 'Distance', 'Amplitude', 'Energy %');
fprintf('%s\n', repmat('-',1,48));
for n = 0:N-1
    fprintf('%-8d %-12.4f %-12.4f %-12.2f\n', ...
        n, n-nu, D_vals(n+1), E_doppler_pct(n+1));
end
fprintf('Total energy: %.4f (should = 1.0)\n\n', sum(E_doppler));

%% =========================================================
%  3. COMBINED 2D ENERGY GRID
%% =========================================================
E_2D = zeros(M, N);
for m = 0:M-1
    for n = 0:N-1
        E_2D(m+1, n+1) = abs(h)^2 * E_delay(m+1) * E_doppler(n+1);
    end
end
E_2D_pct = 100 * E_2D / sum(E_2D(:));

fprintf('=== TOP 10 BINS BY ENERGY (2D combined) ===\n');
fprintf('%-8s %-10s %-10s %-12s\n', 'Delay', 'Doppler', 'Energy', 'Energy %');
fprintf('%s\n', repmat('-',1,44));

% flatten and sort
[sorted_E, idx] = sort(E_2D_pct(:), 'descend');
[m_sort, n_sort] = ind2sub([M N], idx);
for k = 1:10
    fprintf('%-8d %-10d %-12.6f %-12.2f\n', ...
        m_sort(k)-1, n_sort(k)-1, E_2D(idx(k)), sorted_E(k));
end
fprintf('Total accounted by top 10: %.2f%%\n\n', sum(sorted_E(1:10)));

%% =========================================================
%  4. COMPARE OFFSETS — how bleed changes with offset
%% =========================================================
offsets = 0:0.1:0.5;
fprintf('=== NEAREST BIN ENERGY %% vs FRACTIONAL OFFSET ===\n');
fprintf('%-10s %-20s %-20s\n', 'Offset', 'Delay (sinc²)', 'Doppler (Dirichlet²)');
fprintf('%s\n', repmat('-',1,52));

for off = offsets
    % delay: nearest bin energy
    E_d = sinc(off)^2 / sum(sinc((-M:M) - off).^2) * 100;
    
    % doppler: nearest bin energy
    if abs(sin(pi*off/N)) < 1e-10
        d_near = 1;
    else
        d_near = abs(sin(pi*off) / (N * sin(pi*off/N)));
    end
    E_nu = d_near^2 / sum(D_vals.^2) * 100;  % rough comparison
    
    fprintf('%-10.1f %-20.2f %-20.2f\n', off, E_d, E_nu);
end

%% =========================================================
%  5. PLOT
%% =========================================================
figure('Color','k','Position',[80 80 1200 800])

% -- Plot 1: Delay sinc spreading --
subplot(2,3,1)
set(gca,'Color','k','XColor','w','YColor','w','GridColor','w','GridAlpha',0.2)
stem(m_bins, E_delay_pct, 'filled', 'Color',[0.2 0.9 0.4], 'MarkerSize',5)
hold on
xline(tau,'r--','LineWidth',1.5)
xlabel('Delay bin m','Color','w')
ylabel('Energy %','Color','w')
title(sprintf('Delay sinc² spreading\n\\tau = %.1f', tau),'Color','w')
grid on

% -- Plot 2: Doppler Dirichlet spreading --
subplot(2,3,2)
set(gca,'Color','k','XColor','w','YColor','w','GridColor','w','GridAlpha',0.2)
stem(n_bins, E_doppler_pct, 'filled', 'Color',[1.0 0.5 0.1], 'MarkerSize',5)
hold on
xline(nu,'r--','LineWidth',1.5)
xlabel('Doppler bin n','Color','w')
ylabel('Energy %','Color','w')
title(sprintf('Doppler Dirichlet² spreading\n\\nu = %.1f, N = %d', nu, N),'Color','w')
grid on

% -- Plot 3: 2D energy grid --
subplot(2,3,3)
imagesc(0:N-1, 0:M-1, E_2D_pct)
colormap(gca, hot); colorbar
hold on
plot(nu, tau, 'c+', 'MarkerSize',14, 'LineWidth',2)
xlabel('Doppler bin','Color','w')
ylabel('Delay bin','Color','w')
title('2D energy spread (%)','Color','w')
set(gca,'XColor','w','YColor','w','Color','k')

% -- Plot 4: sinc² vs offset --
subplot(2,3,4)
set(gca,'Color','k','XColor','w','YColor','w','GridColor','w','GridAlpha',0.2)
off_fine = 0:0.01:0.5;
near_energy = sinc(off_fine).^2;
plot(off_fine, 100*near_energy, 'Color',[0.2 0.9 0.4], 'LineWidth',2)
xlabel('Fractional offset','Color','w')
ylabel('Nearest bin energy %','Color','w')
title('Delay: nearest bin energy vs offset','Color','w')
grid on; ylim([0 105])

% -- Plot 5: Dirichlet vs offset --
subplot(2,3,5)
set(gca,'Color','k','XColor','w','YColor','w','GridColor','w','GridAlpha',0.2)
diri_near = zeros(size(off_fine));
for i = 1:length(off_fine)
    x = off_fine(i);
    if abs(sin(pi*x/N)) < 1e-10
        diri_near(i) = 1;
    else
        diri_near(i) = abs(sin(pi*x) / (N * sin(pi*x/N)));
    end
end
plot(off_fine, 100*diri_near.^2, 'Color',[1.0 0.5 0.1], 'LineWidth',2)
xlabel('Fractional offset','Color','w')
ylabel('Nearest bin energy %','Color','w')
title(sprintf('Doppler: nearest bin energy vs offset (N=%d)',N),'Color','w')
grid on; ylim([0 105])

% -- Plot 6: 3D surface of 2D spread --
subplot(2,3,6)
set(gca,'Color','k','XColor','w','YColor','w','ZColor','w', ...
    'GridColor','w','GridAlpha',0.2)
[NN, MM] = meshgrid(0:N-1, 0:M-1);
surf(NN, MM, E_2D_pct, 'EdgeColor','none')
colormap(gca, hot)
xlabel('Doppler bin','Color','w')
ylabel('Delay bin','Color','w')
zlabel('Energy %','Color','w')
title('3D energy surface','Color','w')
view(45,35)

sgtitle(sprintf('Fractional delay \\tau=%.1f, Doppler \\nu=%.1f — Energy bleed analysis', ...
    tau, nu), 'Color','w','FontSize',13)