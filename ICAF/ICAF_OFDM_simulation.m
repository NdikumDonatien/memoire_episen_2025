clc;
clear;
close all;

%% Paramètres OFDM
N = 64;                  % Nombre de sous-porteuses
NbSym = 1000;            % Nombre de symboles OFDM
M = 16;                   % Modulation QAM
L = 4;                    % Nombre d'itérations ICAF
ClippingRatio = 1.2;      % Seuil de clipping réaliste

%% Génération des données QAM
data = randi([0 M-1], N, NbSym);
modData = qammod(data, M, 'UnitAveragePower', true);

%% Génération du signal OFDM (IFFT)
ofdmSignal = ifft(modData, N);             % (N x NbSym)
ofdmSignal_vect = ofdmSignal(:);           % Mise à plat

%% === Normalisation : puissance moyenne à 1 ===
P_moy = mean(abs(ofdmSignal_vect).^2);
ofdmSignal = ofdmSignal / sqrt(P_moy);
ofdmSignal_vect = ofdmSignal(:);  % Mise à jour

%% === Statistiques AVANT ICAF ===
pic_before = max(abs(ofdmSignal_vect).^2);
mean_before = mean(abs(ofdmSignal_vect).^2);
papr_before = 10 * log10(pic_before / (mean_before + eps));
energy_before = sum(abs(ofdmSignal_vect).^2) * 1e6;

%% === ICAF ===
x = ofdmSignal;               % Initialisation
papr_evolution = zeros(1, L+1); 
papr_evolution(1) = papr_before;

for iter = 1:L
    for k = 1:NbSym
        sig = x(:,k);
        mag = abs(sig);
        phase = angle(sig);
        clipped_count = sum(mag > ClippingRatio);

        if iter == 1 && k <= 5
            fprintf('Itération %d - Trame %d : %d échantillons clipsés\n', iter, k, clipped_count);
        end

        % Clipping
        mag(mag > ClippingRatio) = ClippingRatio;
        sig_clipped = mag .* exp(1j * phase);

        % Filtrage passe-bas
        Xf = fft(sig_clipped, N);
        H = ones(N, 1); H(N/2+1:end) = 0.5;
        Xf = Xf .* H;
        x(:,k) = ifft(Xf, N);
    end

    % PAPR intermédiaire après cette itération
    x_iter_vect = x(:);
    pic_iter = max(abs(x_iter_vect).^2);
    mean_iter = mean(abs(x_iter_vect).^2);
    papr_evolution(iter+1) = 10 * log10(pic_iter / (mean_iter + eps));
end

x_vect = x(:);  % Final vectorisé

%% === Statistiques APRÈS ICAF ===
pic_after = max(abs(x_vect).^2);
mean_after = mean(abs(x_vect).^2);
papr_after = 10 * log10(pic_after / (mean_after + eps));
energy_after = sum(abs(x_vect).^2) * 1e6;
gain_energy = 100 * (1 - energy_after / (energy_before + eps));

%% === Diagnostics ===
fprintf('\n=== [DIAGNOSTIC PAPR] ===\n');
fprintf('Avant ICAF : pic = %.4f, moyenne = %.4f, PAPR = %.2f dB\n', pic_before, mean_before, papr_before);
fprintf('Après ICAF : pic = %.4f, moyenne = %.4f, PAPR = %.2f dB\n', pic_after, mean_after, papr_after);

fprintf('\n=== [DIAGNOSTIC ÉNERGIE] ===\n');
fprintf('Énergie avant ICAF : %.2f µJ\n', energy_before);
fprintf('Énergie après ICAF : %.2f µJ\n', energy_after);
fprintf('Gain estimé : %.2f %%\n', gain_energy);

fprintf('\n=== [INFO MATRICES] ===\n');
fprintf('Longueur signal OFDM avant : %d\n', length(ofdmSignal_vect));
fprintf('Longueur signal OFDM après : %d\n', length(x_vect));

%% === Figure 1 : Amplitude du signal avant/après ===
figure;
subplot(2,1,1);
plot(abs(ofdmSignal_vect));
title('Amplitude du signal OFDM avant ICAF');
xlabel('Échantillon'); ylabel('|x|');

subplot(2,1,2);
plot(abs(x_vect));
title('Amplitude du signal OFDM après ICAF');
xlabel('Échantillon'); ylabel('|x|');

%% === Figure 2 : CDF du PAPR ===
papr_before_vect = zeros(1, NbSym);
papr_after_vect = zeros(1, NbSym);
for k = 1:NbSym
    sig_orig = ofdmSignal(:,k);
    sig_icaf = x(:,k);
    papr_before_vect(k) = 10 * log10(max(abs(sig_orig).^2) / (mean(abs(sig_orig).^2) + eps));
    papr_after_vect(k) = 10 * log10(max(abs(sig_icaf).^2) / (mean(abs(sig_icaf).^2) + eps));
end

figure;
cdfplot(papr_before_vect); hold on;
cdfplot(papr_after_vect);
legend("Avant ICAF", "Après ICAF");
title("Figure 2 – CDF du PAPR par trame");
xlabel("PAPR (dB)"); ylabel("Probabilité cumulée");
grid on;

%% === Figure 3 : PAPR global au fil des itérations ===
figure;
plot(0:L, papr_evolution, '-o', 'LineWidth', 2);
grid on;
title("Figure 3 – Évolution du PAPR global par itération");
xlabel("Itération"); ylabel("PAPR (dB)");
xticks(0:L);
