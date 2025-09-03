clc; clear; close all;

%% === Paramètres ===
N = 100;
E_init = 0.5;
areaSize = 100;
BS = [areaSize/2, areaSize/2];
numRounds = 2500;
E_elec = 50e-9;
E_fs = 10e-12;
E_mp = 0.0013e-12;
d0 = sqrt(E_fs / E_mp);
packetLength = 4000;
R_comm = 2;  % distance seuil de communication
display_mode = 'grid';  % 'random' ou 'grid'

%% === Initialisation des nœuds ===

rng(42);  % Pour reproductibilité
switch display_mode
    case 'random'
        %% === Initialisation aléatoire des nœuds ===
        for i = 1:N
            x = rand() * areaSize;
            y = rand() * areaSize;
        
            nodes_direct(i) = struct('x', x, 'y', y, 'E', E_init, 'alive', true, 'maxSinkDist', NaN);
            nodes_random(i) = struct('x', x, 'y', y, 'E', E_init, 'alive', true, 'isCH', false);
            nodes_opt(i)    = struct('x', x, 'y', y, 'E', E_init, 'alive', true, 'isCH', false, 'maxSinkDist', NaN);
        end
     case 'grid'
        %% === Initialisation régulière des nœuds ===
        gridSize = ceil(sqrt(N));
        spacing = areaSize / (gridSize + 1);
        
        % Préallocation avec tous les champs requis
        template_direct = struct('x', 0, 'y', 0, 'E', E_init, 'alive', true, 'maxSinkDist', NaN);
        template_random = struct('x', 0, 'y', 0, 'E', E_init, 'alive', true, 'isCH', false);
        template_opt    = struct('x', 0, 'y', 0, 'E', E_init, 'alive', true, 'isCH', false, 'maxSinkDist', NaN);
        
        nodes_direct = repmat(template_direct, 1, N);
        nodes_random = repmat(template_random, 1, N);
        nodes_opt    = repmat(template_opt,    1, N);
        
        count = 0;
        for i = 1:gridSize
            for j = 1:gridSize
                if count >= N, break; end
                count = count + 1;
        
                x = i * spacing;
                y = j * spacing;
        
                nodes_direct(count).x = x; nodes_direct(count).y = y;
                nodes_random(count).x = x; nodes_random(count).y = y;
                nodes_opt(count).x    = x; nodes_opt(count).y    = y;
            end
        end
end

%% === Sélection CH aléatoire ===
nbCH = 32;
CH_rand_idx = randperm(N, nbCH);
for i = CH_rand_idx
    nodes_random(i).isCH = true;
end

%% === Sélection CH optimisé (équilibrée par charge et proximité) ===
nbCH_x = 8; % nombre de blocs horizontaux
nbCH_y = 4; % nombre de blocs verticaux
nbCH = nbCH_x * nbCH_y;

zoneWidthX = areaSize / nbCH_x;
zoneWidthY = areaSize / nbCH_y;

CH_idx_opt = [];

for ix = 1:nbCH_x
    for iy = 1:nbCH_y
        xmin = (ix-1) * zoneWidthX;
        xmax = ix * zoneWidthX;
        ymin = (iy-1) * zoneWidthY;
        ymax = iy * zoneWidthY;

        inZone = find([nodes_opt.x] >= xmin & [nodes_opt.x] < xmax & ...
                      [nodes_opt.y] >= ymin & [nodes_opt.y] < ymax);

        if ~isempty(inZone)
            best_idx = -1;
            best_score = inf;

            cx = mean([nodes_opt(inZone).x]);
            cy = mean([nodes_opt(inZone).y]);

            for idx = inZone
                dists = sqrt((nodes_opt(idx).x - [nodes_opt(inZone).x]).^2 + ...
                             (nodes_opt(idx).y - [nodes_opt(inZone).y]).^2);
                mean_dist = mean(dists);
                score = mean_dist - 0.1 * nodes_opt(idx).E;

                % Optionnel : ajouter pondération par distance au barycentre du bloc
                % d_centre = sqrt((nodes_opt(idx).x - cx)^2 + (nodes_opt(idx).y - cy)^2);
                % score = score + 0.1 * d_centre;

                if score < best_score
                    best_score = score;
                    best_idx = idx;
                end
            end

            if best_idx > 0
                nodes_opt(best_idx).isCH = true;
                CH_idx_opt(end+1) = best_idx;
            end
        end
    end
end


CH_idx_opt = find([nodes_opt.isCH]);
CH_idx_rand = find([nodes_random.isCH]);

% === TRAJECTOIRE SERPENTINE ===
% Paramètres : nombre de lignes (horizontales) et colonnes (verticales)
%nbCH_x = 4;
%nbCH_y = 2;

CH_positions = [nodes_opt(CH_idx_opt).x; nodes_opt(CH_idx_opt).y]';
nbCHs = size(CH_positions, 1);

CH_grid = cell(nbCH_y, nbCH_x);
for idx = 1:nbCHs
    ch_pos = CH_positions(idx,:);
    ix = ceil(ch_pos(1) / (areaSize / nbCH_x));
    iy = ceil(ch_pos(2) / (areaSize / nbCH_y));
    CH_grid{iy, ix} = [CH_grid{iy, ix}; ch_pos];
end

ordered_CH_positions = [];
for iy = 1:nbCH_y
    if mod(iy,2)==1
        x_range = 1:nbCH_x;
    else
        x_range = nbCH_x:-1:1;
    end
    for ix = x_range
        if ~isempty(CH_grid{iy, ix})
            for pt = 1:size(CH_grid{iy, ix},1)
                ordered_CH_positions = [ordered_CH_positions; CH_grid{iy, ix}(pt,:)];
            end
        end
    end
end

interp_per_link = ceil(numRounds / nbCHs);
smooth_path = [];

for k = 1:nbCHs
    p1 = ordered_CH_positions(k,:);
    p2 = ordered_CH_positions(mod(k,nbCHs)+1,:);
    x_vals = linspace(p1(1), p2(1), interp_per_link);
    y_vals = linspace(p1(2), p2(2), interp_per_link);
    smooth_path = [smooth_path; [x_vals(:), y_vals(:)]];
end

MS_positions = smooth_path(1:numRounds,:);


%% === Figure 1 : Répartition sans CH ===
figure;
plot([nodes_direct.x], [nodes_direct.y], 'bo');
hold on; plot(BS(1), BS(2), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'k');
title("Figure 1 : Répartition des capteurs (sans CH)");
legend("Capteurs", "Sink"); grid on; xlabel("x (m)"); ylabel("y (m)");

%% === Figure 2 : CH aléatoires ===
figure;
hold on; grid on;
for i = 1:N
    if nodes_random(i).isCH
        plot(nodes_random(i).x, nodes_random(i).y, 'rs', 'MarkerFaceColor', 'r');
    else
        plot(nodes_random(i).x, nodes_random(i).y, 'bo');
    end
end
plot(BS(1), BS(2), 'kp', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
legend('Membres', 'CH', 'Sink');
title('Figure 2 : Répartition CH aléatoire');
xlabel('x (m)'); ylabel('y (m)');

% === Liaisons membres → CH
CHs = nodes_random(CH_idx_rand);
for i = 1:N
    if nodes_random(i).isCH, continue; end
    dists = sqrt((nodes_random(i).x - [CHs.x]).^2 + ...
                 (nodes_random(i).y - [CHs.y]).^2);
    [~, idxCH] = min(dists);
    ch = CHs(idxCH);
    plot([nodes_random(i).x, ch.x], [nodes_random(i).y, ch.y], 'g--');
end

% === Liaisons CH → Sink
for i = CH_idx_rand
    plot([nodes_random(i).x, BS(1)], [nodes_random(i).y, BS(2)], 'k-');
end


%% === Figure 3 : CH optimisés ===
figure;
hold on; grid on;
for i = 1:N
    if nodes_opt(i).isCH
        plot(nodes_opt(i).x, nodes_opt(i).y, 'ms', 'MarkerFaceColor', 'm');
    else
        plot(nodes_opt(i).x, nodes_opt(i).y, 'bo');
    end
end
plot(BS(1), BS(2), 'kp', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
legend('Membres', 'CH optimisés', 'Sink');
title('Figure 3 : Répartition CH optimisés');
xlabel('x (m)'); ylabel('y (m)');

% === Liaisons membres → CH
CHs = nodes_opt(CH_idx_opt);
for i = 1:N
    if nodes_opt(i).isCH, continue; end
    dists = sqrt((nodes_opt(i).x - [CHs.x]).^2 + ...
                 (nodes_opt(i).y - [CHs.y]).^2);
    [~, idxCH] = min(dists);
    ch = CHs(idxCH);
    plot([nodes_opt(i).x, ch.x], [nodes_opt(i).y, ch.y], 'g--');
end

% === Liaisons CH → Sink
for i = CH_idx_opt
    plot([nodes_opt(i).x, BS(1)], [nodes_opt(i).y, BS(2)], 'k-');
end

%% === Figure 4 : CH optimisés + trajectoire + liaisons dynamiques ===
figure; hold on; grid on;

% Trajectoire complète
plot(MS_positions(:,1), MS_positions(:,2), 'k--');

% Noeuds
for i = 1:N
    if nodes_opt(i).isCH
        plot(nodes_opt(i).x, nodes_opt(i).y, 'ms', 'MarkerFaceColor', 'm');
    else
        plot(nodes_opt(i).x, nodes_opt(i).y, 'bo');
    end
end

% Afficher la position initiale du Sink mobile
plot(MS_positions(1,1), MS_positions(1,2), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'k');

% Liaisons membres → CH
CHs = nodes_opt(CH_idx_opt);
for i = 1:N
    if nodes_opt(i).isCH, continue; end
    dists = sqrt((nodes_opt(i).x - [CHs.x]).^2 + (nodes_opt(i).y - [CHs.y]).^2);
    [~, idxCH] = min(dists);
    ch = CHs(idxCH);
    plot([nodes_opt(i).x, ch.x], [nodes_opt(i).y, ch.y], 'g--');
end

% === Liaisons CH → MS (unique, réaliste) ===
for i = CH_idx_opt
    ch = nodes_opt(i);
    
    % Cherche la position du MS à distance R_comm (seuil)
    dists = sqrt((MS_positions(:,1) - ch.x).^2 + (MS_positions(:,2) - ch.y).^2);
    in_range = find(dists <= R_comm);
    
    if ~isempty(in_range)
        % On prend la première position atteignable (ou une aléatoire selon stratégie)
        idx_use = in_range(1);
        ms_collect = MS_positions(idx_use,:);
        
        % Placer MS à exactement R_comm de distance (directionnel)
        theta = atan2(ms_collect(2) - ch.y, ms_collect(1) - ch.x);
        ms_virtual = ch.x + R_comm*cos(theta);  % x
        ms_virtual_y = ch.y + R_comm*sin(theta); % y
        ms_virtual = [ms_virtual, ms_virtual_y];

        % Liaison CH → MS (longueur ≈ R_comm)
        plot([ch.x, ms_virtual(1)], [ch.y, ms_virtual(2)], 'r-', 'LineWidth', 1.2);
        
        % Marquer MS virtuel à portée
        plot(ms_virtual(1), ms_virtual(2), 'p', 'MarkerSize', 10, ...
     'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'w');  % pentagramme ou 'o' selon goût

    end
end


legend('Trajectoire', 'Capteurs', 'CH', 'Sink mobile', 'Membres → CH', 'CH → MS (échant.)');
title('Figure 4 améliorée : CH + Trajectoire + Liaisons mobiles');
xlabel('x (m)'); ylabel('y (m)');

%% === Figure 5 corrigée : Transmission directe membres → MS associé à leur CH ===
figure; hold on; grid on;

% Trajectoire complète du MS
plot(MS_positions(:,1), MS_positions(:,2), 'k--');

% Capteurs et CH
for i = 1:N
    if nodes_opt(i).isCH
        plot(nodes_opt(i).x, nodes_opt(i).y, 'ms', 'MarkerFaceColor', 'm'); % CHs (référence)
    else
        plot(nodes_opt(i).x, nodes_opt(i).y, 'bo');  % membres
    end
end

% Position initiale du MS
plot(MS_positions(1,1), MS_positions(1,2), 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'k');

% MS virtuels (même que figure 4)
for i = CH_idx_opt
    ch = nodes_opt(i);

    % Chercher la première position atteignable du MS
    dists = sqrt((MS_positions(:,1) - ch.x).^2 + (MS_positions(:,2) - ch.y).^2);
    in_range = find(dists <= R_comm);

    if ~isempty(in_range)
        idx_use = in_range(1);
        ms_collect = MS_positions(idx_use,:);

        % Position exacte du MS virtuel
        theta = atan2(ms_collect(2) - ch.y, ms_collect(1) - ch.x);
        ms_virtual = [ch.x + R_comm*cos(theta), ch.y + R_comm*sin(theta)];

        % Afficher l'étoile identique à la figure 4
        plot(ms_virtual(1), ms_virtual(2), 'p', 'MarkerSize', 10, ...
             'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'w');

        % Membres du cluster → MS
        members_idx = find(~[nodes_opt.isCH]);
        for j = members_idx
            d_m = norm([nodes_opt(j).x, nodes_opt(j).y] - [ch.x, ch.y]);
            is_closest = true;

            for k = CH_idx_opt
                if k == i, continue; end
                d_other = norm([nodes_opt(j).x, nodes_opt(j).y] - [nodes_opt(k).x, nodes_opt(k).y]);
                if d_other < d_m
                    is_closest = false;
                    break;
                end
            end

            if is_closest
                % Tracer liaison membre → MS virtuel en vert
                plot([nodes_opt(j).x, ms_virtual(1)], [nodes_opt(j).y, ms_virtual(2)], 'g--');
            end
        end
    end
end

legend('Trajectoire MS', 'Capteurs', 'CH (réf.)', 'Sink mobile', ...
       'Membre → MS (via CH associé)');
title('Figure 5 corrigée : Liaisons directes membres → MS (via CH associé)');
xlabel('x (m)'); ylabel('y (m)');

%% === SIMULATION MULTI-ROUND ===
energy_direct = zeros(1,numRounds); alive_direct = zeros(1,numRounds);
energy_random = zeros(1,numRounds); alive_random = zeros(1,numRounds);
energy_opt    = zeros(1,numRounds); alive_opt    = zeros(1,numRounds);

packets_recv_direct = zeros(1, numRounds);
packets_recv_random = zeros(1, numRounds);
packets_recv_opt    = zeros(1, numRounds);
packets_recv_mobile = zeros(1, numRounds);

packets_sent_direct = zeros(1, numRounds);
packets_sent_random = zeros(1, numRounds);
packets_sent_opt     = zeros(1, numRounds);
packets_sent_mobile  = zeros(1, numRounds);
packets_sent_star    = zeros(1, numRounds);

nodes_opt_tmp = nodes_opt;
nodes_mobile = nodes_opt;
nodes_star = nodes_opt;
[nodes_star(CH_idx_opt).isCH] = deal(false);

for r = 1:numRounds

    % === Transmission DIRECT : capteurs → Sink ===
    sent_count = 0;
    recv_count = 0;
    
    for i = 1:N
        if ~nodes_direct(i).alive, continue; end
    
        d = norm([nodes_direct(i).x, nodes_direct(i).y] - BS);
        if d < d0
            E = packetLength * E_elec + packetLength * E_fs * d^2;
        else
            E = packetLength * E_elec + packetLength * E_mp * d^4;
        end
    
        nodes_direct(i).E = nodes_direct(i).E - E;
    
        sent_count = sent_count + 1;  % Paquet émis
    
        if nodes_direct(i).E > 0
            recv_count = recv_count + 1;  % Paquet reçu
        else
            nodes_direct(i).alive = false;
            nodes_direct(i).E = 0;
        end
    end
    
    alive_direct(r) = sum([nodes_direct.alive]);
    energy_direct(r) = mean([nodes_direct.E]);
    
    packets_sent_direct(r) = sent_count;
    packets_recv_direct(r) = recv_count;
    
    % RANDOM CH
    CHs = nodes_random(CH_idx_rand);
    recv_count = 0;
    sent_count = 0;
    
    for i = 1:N
        if ~nodes_random(i).alive || nodes_random(i).isCH, continue; end
    
        % Distance vers CH le plus proche
        dists = sqrt((nodes_random(i).x - [CHs.x]).^2 + (nodes_random(i).y - [CHs.y]).^2);
        [dmin, idxCH] = min(dists);
        ch_idx = CH_idx_rand(idxCH);
    
        % Transmission vers CH
        E_tx = packetLength * E_elec + packetLength * E_fs * dmin^2;
        nodes_random(i).E = nodes_random(i).E - E_tx;
    
        sent_count = sent_count + 1;  % Paquet émis
    
        if nodes_random(i).E <= 0
            nodes_random(i).alive = false;
            nodes_random(i).E = 0;
            continue;
        end
    
        % CH reçoit (seulement s'il est vivant)
        if nodes_random(ch_idx).alive
            recv_count = recv_count + 1;  % Paquet reçu
            E_rx = packetLength * (E_elec + E_elec);
            nodes_random(ch_idx).E = nodes_random(ch_idx).E - E_rx;
    
            if nodes_random(ch_idx).E <= 0
                nodes_random(ch_idx).alive = false;
                nodes_random(ch_idx).E = 0;
            end
        end
    end
    
    packets_sent_random(r) = sent_count;
    packets_recv_random(r) = recv_count;
    
    % Transmission CHs → Sink
    for i = CH_idx_rand
        if ~nodes_random(i).alive, continue; end
        d = norm([nodes_random(i).x, nodes_random(i).y] - BS);
        E = packetLength * E_elec + packetLength * E_fs * d^2;
        nodes_random(i).E = nodes_random(i).E - E;
    end
    
    nodes_random = arrayfun(@(n) setfield(n, 'alive', n.E > 0), nodes_random);

    % === OPTIMIZED CH (modifié pour utiliser nodes_opt_tmp) ===
    CHs = nodes_opt_tmp(CH_idx_opt);
    recv_count = 0;
    sent_count = 0;
    recv_counts_CH = zeros(1, N);  % compteur pour paquets reçus par chaque CH
    
    for i = 1:N
        if ~nodes_opt_tmp(i).alive || nodes_opt_tmp(i).isCH, continue; end
    
        % Trouver CH associé (le plus proche)
        dists = sqrt((nodes_opt_tmp(i).x - [CHs.x]).^2 + (nodes_opt_tmp(i).y - [CHs.y]).^2);
        [dmin, idxCH] = min(dists);
        ch_idx = CH_idx_opt(idxCH);
    
        % TX vers CH (le capteur)
        E_tx = packetLength * E_elec + packetLength * E_fs * dmin^2;
        nodes_opt_tmp(i).E = nodes_opt_tmp(i).E - E_tx;
    
        sent_count = sent_count + 1;  % Paquet émis
    
        if nodes_opt_tmp(i).E <= 0
            nodes_opt_tmp(i).alive = false;
            nodes_opt_tmp(i).E = 0;
            continue;
        end
    
        % Comptage pour traitement de l'énergie CH plus tard
        if nodes_opt_tmp(ch_idx).alive
            recv_counts_CH(ch_idx) = recv_counts_CH(ch_idx) + 1;
            recv_count = recv_count + 1;  % Paquet reçu
        end
    end
    
    % Appliquer énergie de réception aux CH en une fois
    for i = CH_idx_opt
        if ~nodes_opt_tmp(i).alive, continue; end
        n_recv = recv_counts_CH(i);
        E_rx_total = n_recv * packetLength * (E_elec + E_elec);  % TX + RX pour fusion
        nodes_opt_tmp(i).E = nodes_opt_tmp(i).E - E_rx_total;
    end
    
    % TX CH → Sink fixe
    for i = CH_idx_opt
        if ~nodes_opt_tmp(i).alive, continue; end
        d = norm([nodes_opt_tmp(i).x, nodes_opt_tmp(i).y] - BS);
        E = packetLength * E_elec + packetLength * E_fs * d^2;
        nodes_opt_tmp(i).E = nodes_opt_tmp(i).E - E;
    end
    
    nodes_opt_tmp = arrayfun(@(n) setfield(n, 'alive', n.E > 0), nodes_opt_tmp);
    
    packets_sent_opt(r) = sent_count;
    packets_recv_opt(r) = recv_count;

    % === Mobile Sink + CH optimisés ===
    mobile_sink = MS_positions(r, :);
    CHs = nodes_mobile(CH_idx_opt);
    recv_count = 0;
    sent_count = 0;
    recv_counts_CH = zeros(1, N);  % nombre de paquets reçus par chaque CH
    
    for i = 1:N
        if ~nodes_mobile(i).alive || nodes_mobile(i).isCH, continue; end
    
        % Trouver CH associé (le plus proche)
        dists = sqrt((nodes_mobile(i).x - [CHs.x]).^2 + ...
                     (nodes_mobile(i).y - [CHs.y]).^2);
        [dmin, idxCH] = min(dists);
        ch_idx = CH_idx_opt(idxCH);
    
        % Transmission capteur → CH
        E_tx = packetLength * E_elec + packetLength * E_fs * dmin^2;
        nodes_mobile(i).E = nodes_mobile(i).E - E_tx;
    
        sent_count = sent_count + 1;  % Paquet émis
    
        if nodes_mobile(i).E <= 0
            nodes_mobile(i).alive = false;
            nodes_mobile(i).E = 0;
            continue;
        end
    
        % Si le CH est vivant, accumuler réception
        if nodes_mobile(ch_idx).alive
            recv_counts_CH(ch_idx) = recv_counts_CH(ch_idx) + 1;
            recv_count = recv_count + 1;  % Paquet reçu
        end
    end
    
    % Appliquer énergie de réception aux CH (réception + agrégation)
    for i = CH_idx_opt
        if ~nodes_mobile(i).alive, continue; end
        n_recv = recv_counts_CH(i);
        E_rx_total = n_recv * packetLength * (E_elec + E_elec);
        nodes_mobile(i).E = nodes_mobile(i).E - E_rx_total;
    end
    
    % Transmission CH → Mobile Sink à distance ≈ R_comm
    for i = CH_idx_opt
        if ~nodes_mobile(i).alive, continue; end
        d = R_comm;
        E = packetLength * E_elec + packetLength * E_fs * d^2;
        nodes_mobile(i).E = nodes_mobile(i).E - E;
    end
    
    nodes_mobile = arrayfun(@(n) setfield(n, 'alive', n.E > 0), nodes_mobile);
    
    packets_sent_mobile(r) = sent_count;
    packets_recv_mobile(r) = recv_count;
    
    % NOUVEAU SCENARIO : Membres (incl. ex-CH) → MS (passant proche du CH associé)
    recv_count = 0;
    sent_count = 0;
    
    for i = 1:N
        if ~nodes_star(i).alive, continue; end  % Inclut les CH désormais simples capteurs
    
        % 1. CH de référence (point de ralliement logique)
        dists_CH = sqrt((nodes_star(i).x - [nodes_opt(CH_idx_opt).x]).^2 + ...
                        (nodes_star(i).y - [nodes_opt(CH_idx_opt).y]).^2);
        [~, idxCH] = min(dists_CH);
        ch_pos = [nodes_opt(CH_idx_opt(idxCH)).x, nodes_opt(CH_idx_opt(idxCH)).y];
    
        % 2. Vérifier si le MS passe proche du CH (le CH est un point de ralliement, pas un relai)
        dists_MS_CH = sqrt((MS_positions(:,1) - ch_pos(1)).^2 + ...
                           (MS_positions(:,2) - ch_pos(2)).^2);
        in_range = find(dists_MS_CH <= R_comm);
    
        if ~isempty(in_range)
            % 3. Transmission si le MS est à portée du CH (≈ R_comm du capteur aussi)
            dist_to_CH = norm([nodes_star(i).x, nodes_star(i).y] - ch_pos);
            d_tx = dist_to_CH + R_comm;  % Estimation de distance effective vers MS
    
            % Consommation énergie (modèle free space ou multi-path)
            if d_tx < d0
                E_tx = packetLength * E_elec + packetLength * E_fs * d_tx^2;
            else
                E_tx = packetLength * E_elec + packetLength * E_mp * d_tx^4;
            end
    
            nodes_star(i).E = nodes_star(i).E - E_tx;
            sent_count = sent_count + 1;  % Paquet émis
    
            if nodes_star(i).E > 0
                recv_count = recv_count + 1;  % Paquet reçu
            else
                nodes_star(i).E = 0;
                nodes_star(i).alive = false;
            end
        end
    end
    
    nodes_star = arrayfun(@(n) setfield(n, 'alive', n.E > 0), nodes_star);
    
    packets_sent_star(r) = sent_count;
    packets_recv_star(r) = recv_count;

    % Stats ()
    energy_mobile(r) = mean([nodes_mobile.E]);
    alive_mobile(r)  = sum([nodes_mobile.alive]);

    energy_direct(r) = mean([nodes_direct.E]);
    alive_direct(r)  = sum([nodes_direct.alive]);

    energy_random(r) = mean([nodes_random.E]);
    alive_random(r)  = sum([nodes_random.alive]);

    energy_opt(r) = mean([nodes_opt_tmp.E]);
    alive_opt(r)  = sum([nodes_opt_tmp.alive]);

    energy_star(r) = mean([nodes_star.E]);
    alive_star(r)  = sum([nodes_star.alive]);
end

%% === FIGURE 6: Comparaisons énéergétique et durrée de vie des stratégies ===
figure;

% -------- ÉNERGIE --------
subplot(2,1,1);
plot(1:numRounds, energy_direct, 'r--', ...
     1:numRounds, energy_random, 'b-', ...
     1:numRounds, energy_opt, 'm-.', ...
     1:numRounds, energy_mobile, 'k-', ...
     1:numRounds, energy_star, 'c-');  % Ajouté
legend("Direct", "CH Aléatoire", "CH Optimisé", "CH + MS", "Membres → MS (direct)");
xlabel("Rounds"); ylabel("Énergie moyenne (J)");
title("Comparaison : Évolution de l'énergie moyenne");
grid on;

% -------- NŒUDS VIVANTS --------
subplot(2,1,2);
plot(1:numRounds, alive_direct, 'r--', ...
     1:numRounds, alive_random, 'b-', ...
     1:numRounds, alive_opt, 'm-.', ...
     1:numRounds, alive_mobile, 'k-', ...
     1:numRounds, alive_star, 'c-');
legend("Direct", "CH Aléatoire", "CH Optimisé", "CH + MS", "Membres → MS (direct)");
xlabel("Rounds"); ylabel("Nœuds vivants");
title("Comparaison : Évolution du nombre de nœuds vivants");
grid on;

%% === FIGURE 7: Paquets reçus et Taux de perte ===
figure;

% -------- Paquets reçus --------
subplot(2,1,1);
plot(1:numRounds, packets_recv_direct, 'r--', ...
     1:numRounds, packets_recv_random, 'b-', ...
     1:numRounds, packets_recv_opt, 'm-.', ...
     1:numRounds, packets_recv_mobile, 'k-', ...
     1:numRounds, packets_recv_star, 'c-');
legend("Direct", "CH Aléatoire", "CH Optimisé", "CH + MS", "Membres → MS (direct)");
xlabel("Rounds"); ylabel("Paquets reçus");
title("Comparaison : Nombre de paquets reçus (qualité de transmission)");
grid on;

% -------- Taux de perte --------
subplot(2,1,2);
loss_direct = (1 - packets_recv_direct/N) * 100;
loss_random = (1 - packets_recv_random/N) * 100;
loss_opt    = (1 - packets_recv_opt/N) * 100;
loss_mobile = (1 - packets_recv_mobile/N) * 100;
loss_star   = (1 - packets_recv_star/N) * 100;

plot(1:numRounds, loss_direct, 'r--', ...
     1:numRounds, loss_random, 'b-', ...
     1:numRounds, loss_opt, 'm-.', ...
     1:numRounds, loss_mobile, 'k-', ...
     1:numRounds, loss_star, 'c-');
legend("Direct", "CH Aléatoire", "CH Optimisé", "CH + MS", "Membres → MS (direct)");
xlabel("Rounds"); ylabel("Taux de perte (%)");
title("Comparaison : Taux de perte des paquets");
grid on;



%% === STATS FINALES : Paquets reçus cumulés et taux de réception ===
total_recv_direct = sum(packets_recv_direct);
total_recv_random = sum(packets_recv_random);
total_recv_opt    = sum(packets_recv_opt);
total_recv_mobile = sum(packets_recv_mobile);
total_recv_star = sum(packets_recv_star);

total_sent_direct = sum(packets_sent_direct);
total_sent_random = sum(packets_sent_random);
total_sent_opt    = sum(packets_sent_opt);
total_sent_mobile = sum(packets_sent_mobile);
total_sent_star   = sum(packets_sent_star);

fprintf("\n--- RÉSUMÉ FINAL ---\n");

fprintf("Total paquets reçus (Direct)      : %d / %d (%.2f%%)\n", ...
    total_recv_direct, total_sent_direct, 100*total_recv_direct/(total_sent_direct));
fprintf("Total paquets reçus (CH Aléatoire): %d / %d (%.2f%%)\n", ...
    total_recv_random, total_sent_random, 100*total_recv_random/(total_sent_random));
fprintf("Total paquets reçus (CH Optimisé) : %d / %d (%.2f%%)\n", ...
    total_recv_opt, total_sent_opt, 100*total_recv_opt/(total_sent_opt));
fprintf("Total paquets reçus (CH + Mobile) : %d / %d (%.2f%%)\n", ...
    total_recv_mobile, total_sent_opt, 100*total_recv_mobile/(total_sent_mobile));
fprintf("Total paquets reçus (Membres → MS direct): %d / %d (%.2f%%)\n", ...
    total_recv_star, total_sent_star, 100*total_recv_star/(total_sent_star));