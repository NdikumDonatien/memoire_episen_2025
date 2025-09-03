clc; clear; close all;

%% Paramètres OFDM
N = 64;
NbSym = 1000; % pour rapidité
M = 16;
L = 4; % Itérations ICAF
SNR_dB = 25;  % SNR fixe pour le canal AWGN

% ✅ Liste étendue de Clipping Ratios
CR_vect = [0.01:0.01:0.2, 0.25:0.05:2];
PAPR_results = zeros(size(CR_vect));
SER_results = zeros(size(CR_vect));

%% Génération des données
rng(42); % graine fixe
data = randi([0 M-1], N, NbSym);
modData = qammod(data, M, 'UnitAveragePower', true);
ofdmSignal = ifft(modData, N);
ofdmSignal = ofdmSignal / sqrt(mean(abs(ofdmSignal(:)).^2)); % normalisation
ofdmSignal_vect = ofdmSignal(:);
PAPR_reference = 10*log10(max(abs(ofdmSignal_vect).^2) / mean(abs(ofdmSignal_vect).^2));

%% Boucle Clipping Ratio
for idx = 1:length(CR_vect)
    CR = CR_vect(idx);
    x = ofdmSignal;

    for iter = 1:L
        for k = 1:NbSym
            sig = x(:,k);
            mag = abs(sig);
            phase = angle(sig);
            mag(mag > CR) = CR;
            sig_clipped = mag .* exp(1j * phase);

            % Filtrage
            Xf = fft(sig_clipped);
            H = ones(N,1); H(N/2+1:end) = 0.5;
            x(:,k) = ifft(Xf .* H);
        end
    end

    x_vect = x(:);
    PAPR_results(idx) = 10 * log10(max(abs(x_vect).^2) / mean(abs(x_vect).^2));

    %% Calcul du SER (canal AWGN)
    y = x + awgn(x, SNR_dB, 'measured');
    demod = qamdemod(fft(y, N), M, 'UnitAveragePower', true);
    SER_results(idx) = sum(demod(:) ~= data(:)) / numel(data);
end

%% Affichage combiné
figure;
yyaxis left;
plot(CR_vect, PAPR_results, 'b-o', 'DisplayName','PAPR après ICAF');
yline(PAPR_reference, 'r--', 'DisplayName','PAPR sans ICAF');
ylabel('PAPR moyen (dB)');

yyaxis right;
semilogy(CR_vect, SER_results, 'm-s', 'DisplayName','SER');
ylabel('Taux d''erreur symbole (SER)');

xlabel('Clipping Ratio (CR)');
title('Impact du Clipping Ratio sur PAPR et SER');
legend('Location','northwest');
grid on;
