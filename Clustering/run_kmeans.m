function CH_idx = run_kmeans(nodes, nbCH)
% CH selection using K-means clustering

% Extraire les positions
positions = reshape([nodes.x; nodes.y], 2, [])';

% Appliquer K-means
[idx, centroids] = kmeans(positions, nbCH);

CH_idx = zeros(1, nbCH);

% Pour chaque cluster, choisir le nœud le plus proche du centroïde
for k = 1:nbCH
    cluster_nodes = find(idx == k);
    dists = vecnorm(positions(cluster_nodes,:) - centroids(k,:), 2, 2);
    [~, minIdx] = min(dists);
    CH_idx(k) = cluster_nodes(minIdx);
end
end