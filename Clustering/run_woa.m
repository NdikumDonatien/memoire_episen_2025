function CH_idx = run_woa(nodes, nbCH, maxIter)
    N = length(nodes);
    popSize = 30;
    dim = nbCH;

    whales = zeros(popSize, dim);
    scores = inf(popSize, 1);

    for i = 1:popSize
        whales(i,:) = randperm(N, dim);
        scores(i) = cost_function(nodes, whales(i,:));
    end

    [bestScore, bestIdx] = min(scores);
    bestWhale = whales(bestIdx,:);

    for iter = 1:maxIter
        a = 2 - iter * (2 / maxIter);
        for i = 1:popSize
            r = rand();
            A = 2 * a * r - a;
            C = 2 * r;

            if rand() < 0.5
                D = abs(C * bestWhale - whales(i,:));
                newPos = bestWhale - A * D;
            else
                randWhale = whales(randi(popSize), :);
                D = abs(randWhale - whales(i,:));
                newPos = D .* exp(-2 * r) .* cos(2 * pi * r) + bestWhale;
            end

            newPos = round(newPos);
            newPos = max(1, min(N, newPos));
            newPos = unique(newPos);

            while length(newPos) < dim
                newIdx = randi(N);
                if ~ismember(newIdx, newPos)
                    newPos(end+1) = newIdx;
                end
            end

            newScore = cost_function(nodes, newPos);
            if newScore < scores(i)
                whales(i,:) = newPos;
                scores(i) = newScore;
                if newScore < bestScore
                    bestScore = newScore;
                    bestWhale = newPos;
                end
            end
        end
    end

    CH_idx = bestWhale;
end

function score = cost_function(nodes, CH_idx)
    totalDist = 0;
    for i = 1:length(nodes)
        if ~ismember(i, CH_idx)
            dists = sqrt((nodes(i).x - [nodes(CH_idx).x]).^2 + ...
                         (nodes(i).y - [nodes(CH_idx).y]).^2);
            totalDist = totalDist + min(dists);
        end
    end
    score = totalDist / length(nodes);
end