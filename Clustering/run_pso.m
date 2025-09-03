function CH_idx = run_pso(nodes, nbCH, maxIter)
    N = length(nodes);
    swarmSize = 30;
    dim = nbCH;

    particles = zeros(swarmSize, dim);
    velocities = zeros(swarmSize, dim);
    pBest = zeros(swarmSize, dim);
    pBestScore = inf(swarmSize, 1);

    gBest = [];
    gBestScore = inf;

    for i = 1:swarmSize
        particles(i,:) = randperm(N, dim);
        pBest(i,:) = particles(i,:);
        pBestScore(i) = cost_function(nodes, particles(i,:));
        if pBestScore(i) < gBestScore
            gBest = pBest(i,:);
            gBestScore = pBestScore(i);
        end
    end

    for iter = 1:maxIter
        for i = 1:swarmSize
            velocities(i,:) = 0.5 * velocities(i,:) ...
                            + 0.5 * (pBest(i,:) - particles(i,:)) ...
                            + 0.5 * (gBest - particles(i,:));

            particles(i,:) = round(particles(i,:) + velocities(i,:));
            particles(i,:) = max(1, min(N, particles(i,:)));
            temp = unique(particles(i,:));
            % Compléter si le nombre de CHs est insuffisant
            while length(temp) < dim
                newIdx = randi(N);
                if ~ismember(newIdx, temp)
                    temp(end+1) = newIdx;
                end
            end
            
            particles(i,:) = temp;

            while length(particles(i,:)) < dim
                newIdx = randi(N);
                if ~ismember(newIdx, particles(i,:))
                    particles(i,end+1) = newIdx;
                end
            end

            score = cost_function(nodes, particles(i,:));
            if score < pBestScore(i)
                pBest(i,:) = particles(i,:);
                pBestScore(i) = score;
                if score < gBestScore
                    gBest = particles(i,:);
                    gBestScore = score;
                end
            end
        end
    end

    CH_idx = gBest;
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