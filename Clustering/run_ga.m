function CH_idx = run_ga(nodes, nbCH, maxIter)
% Genetic Algorithm for CH selection with guaranteed nbCH distinct CHs

N = length(nodes);
positions = reshape([nodes.x; nodes.y], 2, [])';

% Initialisation de la population
popSize = 30;
pop = rand(popSize, nbCH, 2); % CH positions (x,y)

for iter = 1:maxIter
    fitness = zeros(popSize,1);
    for i = 1:popSize
        ch_pos = squeeze(pop(i,:,:));
        dists = pdist2(positions, ch_pos);
        minDists = min(dists, [], 2);
        fitness(i) = sum(minDists); % Minimiser la distance totale
    end

    % Sélection des meilleurs individus
    [~, idx] = sort(fitness);
    elite = pop(idx(1:5),:,:);

    % Croisement et mutation
    newPop = elite;
    while size(newPop,1) < popSize
        p1 = elite(randi(5),:,:);
        p2 = elite(randi(5),:,:);
        child = (p1 + p2)/2 + 0.01*randn(size(p1));
        newPop = cat(1, newPop, child);
    end
    pop = newPop;
end

% Sélection finale des CHs
bestCHpos = squeeze(pop(1,:,:));
dists = pdist2(positions, bestCHpos);

% Trouver les nbCH capteurs les plus proches des positions optimisées
[~, closestIdx] = min(dists, [], 1); % indices des capteurs les plus proches
CH_idx = unique(closestIdx);

% Si doublons, compléter avec les capteurs les plus proches restants
if length(CH_idx) < nbCH
    remaining = setdiff(1:N, CH_idx);
    extra_needed = nbCH - length(CH_idx);
    all_dists = min(dists(:, setdiff(1:nbCH, closestIdx)), [], 2);
    [~, extraIdx] = sort(all_dists);
    CH_idx = [CH_idx, remaining(extraIdx(1:extra_needed))];
end
end