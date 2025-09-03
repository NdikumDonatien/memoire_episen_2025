clc; clear; close all;

%% === Paramètres du réseau ===
N = 100;                      % Nombre total de capteurs
areaSize = 100;              % Taille de la zone (m)
BS = [areaSize/2, areaSize/2];% Position du Sink
nbCH = N/10;                   % Nombre de CHs
E_node = 0.5;                % Énergie initiale des capteurs
E_CH = 1.0;                  % Énergie initiale des CHs
numRounds = 2500;             % Nombre de rounds simulés

%% === Paramètres radio ===
E_elec = 50e-9;
E_fs = 10e-12;
E_mp = 0.0013e-12;
d0 = sqrt(E_fs / E_mp);
packetLength = 4000;
display_mode = 'random';  % 'random' ou 'grid'

%% === Initialisation des capteurs  ===
rng(42);  % Pour reproductibilité
switch display_mode
    case 'grid'
        nodes = init_nodes_grid(N, areaSize, E_node);
    case 'random'
        nodes = init_nodes_random(N, areaSize, E_node);
end
%% === Simulation pour chaque algorithme ===
algos = {'PSO', 'WOA', 'KMEANS', 'GRID'};
results = struct();

for a = 1:length(algos)
    algo = algos{a};
    fprintf('\n--- Simulation %s ---\n', algo);

    % === Sélection des CHs ===
    switch algo
        case 'PSO'
            CH_idx = run_pso(nodes, nbCH, 50);
        case 'WOA'
            CH_idx = run_woa(nodes, nbCH, 50);
        case 'LEACH'
            CH_idx = run_leach(nodes, nbCH);
        case 'KMEANS'
            CH_idx = run_kmeans(nodes, nbCH);
        case 'GRID'
            CH_idx = run_grid(nodes, nbCH);
        case 'RANDOM'
            CH_idx = run_random(nodes, nbCH);
    end

    % === Réinitialisation des nœuds ===
    sim_nodes = nodes;
    for i = CH_idx
        sim_nodes(i).E = E_CH;
    end

    % === Simulation multi-round ===
    energy = zeros(1, numRounds);
    alive = zeros(1, numRounds);
    packets_recv = zeros(1, numRounds);
    packets_to_sink = zeros(1, numRounds);
    CH_buffers = zeros(1, length(CH_idx));  % Nombre de paquets à transmettre par chaque CH

    CH_idx = [];        % CHs initiaux
    CH_idx_prev = [];   % CHs du round précédent
    
    for r = 1:numRounds
        % === Coût énergétique de mise à jour de cluster ===
        if r > 1 && ~isequal(sort(CH_idx), sort(CH_idx_prev))
            for i = 1:N
                if sim_nodes(i).alive && ~ismember(i, CH_idx)
                    sim_nodes(i).E = sim_nodes(i).E - packetLength * E_elec;
                    if sim_nodes(i).E <= 0
                        sim_nodes(i).alive = false;
                        sim_nodes(i).E = 0;
                    end
                end
            end
        end
    
        % === Affectation des capteurs à leur CH le plus proche ===
        cluster_map = zeros(1, N);
        CHs = sim_nodes(CH_idx);
        for i = 1:N
            if ~sim_nodes(i).alive || ismember(i, CH_idx), continue; end
            dists = sqrt((sim_nodes(i).x - [CHs.x]).^2 + (sim_nodes(i).y - [CHs.y]).^2);
            if isempty(dists), continue; end
            [~, idxCH] = min(dists);
            cluster_map(i) = CH_idx(idxCH);
        end
    
        % === Transmission capteurs → CHs ===
        recv_count = 0;
        sink_recv_count = 0;
        CH_buffers = zeros(1, length(CH_idx));
    
        for i = 1:N
            if ~sim_nodes(i).alive || ismember(i, CH_idx), continue; end
    
            ch_idx = cluster_map(i);
            if ch_idx == 0 || ~sim_nodes(ch_idx).alive, continue; end
    
            d = norm([sim_nodes(i).x, sim_nodes(i).y] - [sim_nodes(ch_idx).x, sim_nodes(ch_idx).y]);
            if d < d0
                E_tx = packetLength * E_elec + packetLength * E_fs * d^2;
            else
                E_tx = packetLength * E_elec + packetLength * E_mp * d^4;
            end
            sim_nodes(i).E = sim_nodes(i).E - E_tx;
            if sim_nodes(i).E <= 0
                sim_nodes(i).alive = false;
                sim_nodes(i).E = 0;
                continue;
            end
    
            E_rx = packetLength * E_elec;
            sim_nodes(ch_idx).E = sim_nodes(ch_idx).E - E_rx;
            recv_count = recv_count + 1;
            idxCH_global = find(CH_idx == ch_idx);
            CH_buffers(idxCH_global) = CH_buffers(idxCH_global) + 1;
            if sim_nodes(ch_idx).E <= 0
                sim_nodes(ch_idx).alive = false;
                sim_nodes(ch_idx).E = 0;
            end
        end
    
        % === Transmission CHs → Sink ===
        for i = 1:length(CH_idx)
            ch = CH_idx(i);
            if ~sim_nodes(ch).alive, continue; end
    
            num_packets = CH_buffers(i) + 1;  % +1 pour le paquet propre du CH
            d = norm([sim_nodes(ch).x, sim_nodes(ch).y] - BS);
    
            if d < d0
                E_tx = num_packets * (packetLength * E_elec + packetLength * E_fs * d^2);
            else
                E_tx = num_packets * (packetLength * E_elec + packetLength * E_mp * d^4);
            end
    
            sim_nodes(ch).E = sim_nodes(ch).E - E_tx;
            if sim_nodes(ch).E > 0
                sink_recv_count = sink_recv_count + num_packets;
            else
                sim_nodes(ch).alive = false;
                sim_nodes(ch).E = 0;
            end
        end
    
        % === Statistiques ===
        energy(r) = mean([sim_nodes.E]);
        alive(r) = sum([sim_nodes.alive]);
        packets_recv(r) = recv_count;
        packets_to_sink(r) = sink_recv_count;
    
        % === Sélection des CHs pour le prochain round ===
        alive_idx = find([sim_nodes.alive]);
        if length(alive_idx) < nbCH, break; end
    
        switch algo
            case 'PSO'
                CH_idx_local = run_pso(sim_nodes(alive_idx), nbCH, 50);
            case 'WOA'
                CH_idx_local = run_woa(sim_nodes(alive_idx), nbCH, 50);
            case 'KMEANS'
                CH_idx_local = run_kmeans(sim_nodes(alive_idx), nbCH);
            case 'GRID'
                CH_idx_local = run_grid(sim_nodes(alive_idx), nbCH);
        end
    
        CH_idx_prev = CH_idx;
        CH_idx = alive_idx(CH_idx_local);
    end
    
        % === Stockage des résultats ===
        results.(algo).energy = energy;
        results.(algo).alive = alive;
        results.(algo).packets = packets_recv;
        results.(algo).packets_sink = packets_to_sink;
        results.(algo).CH_idx = CH_idx;
    end

%% === Visualisation des CHs sélectionnés ===
for a = 1:length(algos)
    figure;
    algo = algos{a};
    %%subplot(ceil(length(algos)/2), 2, a);
    hold on; grid on;
    plot([nodes.x], [nodes.y], 'bo');
    plot([nodes(results.(algo).CH_idx).x], [nodes(results.(algo).CH_idx).y], 'rs', 'MarkerFaceColor', 'r');
    plot(BS(1), BS(2), 'kp', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
    title(sprintf('CHs sélectionnés (%s)', algo));
    legend('Capteurs', 'CHs', 'Sink');
    xlabel('x'); ylabel('y');
end

%% === Comparaison énergétique et durée de vie ===
figure;
subplot(2,1,1);
for a = 1:length(algos)
    plot(results.(algos{a}).energy, 'DisplayName', algos{a}); hold on;
end
xlabel('Rounds'); ylabel('Énergie moyenne (J)');
title('Évolution de l`énergie moyenne');
legend; grid on;

subplot(2,1,2);
for a = 1:length(algos)
    plot(results.(algos{a}).alive, 'DisplayName', algos{a}); hold on;
end
xlabel('Rounds'); ylabel('Nœuds vivants');
title('Durée de vie du réseau');
legend; grid on;

%% === Comparaison du nombre de paquets reçus ===
figure;
for a = 1:length(algos)
    plot(results.(algos{a}).packets_sink, 'DisplayName', algos{a}); hold on;
end
xlabel('Rounds'); ylabel('Paquets reçus par les CHs');
title('Nombre de paquets reçus par round');
legend; grid on;

%% === Log des performances finales ===
fprintf('\n=== Résumé des performances ===\n');
for a = 1:length(algos)
    algo = algos{a};
    energy = results.(algo).energy;
    alive = results.(algo).alive;
    packets = results.(algo).packets;
    packets_sink = results.(algo).packets_sink;

    % Métriques
    round_first_death = find(alive < N, 1);
    round_last_death = find(alive == 0, 1);
    total_packets = sum(packets);
    total_packets_sink = sum(packets_sink);
    final_energy = energy(end);

    fprintf('\n[%s]\n', algo);
    fprintf('  ➤ Round de première mort : %d\n', round_first_death);
    fprintf('  ➤ Round de dernière mort : %d\n', round_last_death);
    fprintf('  ➤ Énergie finale moyenne : %.4f J\n', final_energy);
    fprintf('  ➤ Paquets reçus au total par les CHs : %d\n', total_packets);
    fprintf('  ➤ Paquets reçus au total par le sink : %d\n', total_packets_sink);
end