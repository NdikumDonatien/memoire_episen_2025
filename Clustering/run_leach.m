function CH_idx = run_leach(nodes, nbCH)
% LEACH-based CH selection using probabilistic thresholding

N = length(nodes);
CH_idx = [];

% Probabilité cible
p = nbCH / N;

% Boucle jusqu'à obtenir exactement nbCH CHs
while true
    CH_idx = find(rand(1, N) < p);
    CH_idx = unique(CH_idx);

    if length(CH_idx) == nbCH
        break;
    elseif length(CH_idx) > nbCH
        CH_idx = CH_idx(randperm(length(CH_idx), nbCH));
        break;
    end
end
end