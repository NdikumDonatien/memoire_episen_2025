function CH_idx = run_grid(nodes, nbCH)
% Grid-based CH selection

N = length(nodes);
positions = reshape([nodes.x; nodes.y], 2, [])';

% Déterminer les limites
xmin = min(positions(:,1));
xmax = max(positions(:,1));
ymin = min(positions(:,2));
ymax = max(positions(:,2));

% Déterminer la taille de la grille
gridSize = ceil(sqrt(nbCH));
xStep = (xmax - xmin) / gridSize;
yStep = (ymax - ymin) / gridSize;

CH_idx = [];
for i = 0:gridSize-1
    for j = 0:gridSize-1
        if length(CH_idx) >= nbCH
            break;
        end
        xMinCell = xmin + i*xStep;
        xMaxCell = xMinCell + xStep;
        yMinCell = ymin + j*yStep;
        yMaxCell = yMinCell + yStep;

        inCell = find(positions(:,1) >= xMinCell & positions(:,1) < xMaxCell & ...
                      positions(:,2) >= yMinCell & positions(:,2) < yMaxCell);
        if ~isempty(inCell)
            CH_idx(end+1) = inCell(randi(length(inCell)));
        end
    end
end

% Si trop de CHs, on réduit
if length(CH_idx) > nbCH
    CH_idx = CH_idx(randperm(length(CH_idx), nbCH));
end
end