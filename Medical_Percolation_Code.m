
%% MEDICAL PERCOLATION PROJECT
% Comparing network structure and vaccination strategies

clear;
clc;
close all;

rng(1); % Reproducible random results

%% 1. PARAMETERS

L = 40;
N = L^2;

z = 4;
r = z/(N-1);

q_values = 0:0.05:0.90;

nER = 10;       % Independent random networks
nTrials = 20;   % Vaccination trials per network

nQ = length(q_values);

%% 2. GENERATE REGULAR LATTICE

latticeA = makePeriodicLattice(L);

latticeDegree = full(sum(latticeA,2));

fprintf('Regular lattice generated.\n');
fprintf('Number of nodes: %d\n',N);
fprintf('Average degree: %.2f\n',mean(latticeDegree));


%% 3. REGULAR LATTICE: RANDOM AND TARGETED VACCINATION

% Dimensions:
% (vaccination level, trial, strategy)
%
% Strategy 1 = Random vaccination
% Strategy 2 = Targeted vaccination

latticeResults = zeros(nQ,nTrials,2);

for t = 1:nTrials

    % Random vaccination order
    randomOrder = randperm(N);

    % Every lattice node has degree four.
    % Therefore targeted vaccination is equivalent
    % to random vaccination with random tie-breaking.

    targetedOrder = randomOrder;

    for j = 1:nQ

        q = q_values(j);

        latticeResults(j,t,1) = ...
            largestComponentFraction(latticeA,randomOrder,q);

        latticeResults(j,t,2) = ...
            largestComponentFraction(latticeA,targetedOrder,q);

    end

    fprintf('Lattice trial %d of %d completed.\n',t,nTrials);

end


%% 4. RANDOM NETWORK: RANDOM AND TARGETED VACCINATION

% Dimensions:
% (vaccination level, network, trial, strategy)

erResults = zeros(nQ,nER,nTrials,2);

for e = 1:nER

    % Generate a new independent Erdos-Renyi network
    erA = makeERNetwork(N,r);

    % Calculate the original degree of every node
    erDegree = full(sum(erA,2));

    for t = 1:nTrials

        % Random vaccination order
        randomOrder = randperm(N);

        % Targeted vaccination:
        % Highest original degree removed first.
        % Random numbers break ties between equal degrees.

        tieBreaker = rand(N,1);

        [~,targetedOrder] = sortrows( ...
            [-erDegree,tieBreaker],[1 2]);

        for j = 1:nQ

            q = q_values(j);

            erResults(j,e,t,1) = ...
                largestComponentFraction(erA,randomOrder,q);

            erResults(j,e,t,2) = ...
                largestComponentFraction(erA,targetedOrder,q);

        end

    end

    fprintf('Random network %d of %d completed.\n',e,nER);

end


%% 5. CALCULATE MEAN RESULTS

% Average over vaccination trials
latticeMean = squeeze(mean(latticeResults,2));

% Average over networks and vaccination trials
erMean = squeeze(mean(mean(erResults,3),2));


%% 6. PLOT RESULTS

figure('Color','w','Position',[100 100 1100 450]);

% REGULAR LATTICE

subplot(1,2,1);

plot(q_values,latticeMean(:,1),'-o', ...
    'LineWidth',3,'MarkerSize',6);

hold on;

plot(q_values,latticeMean(:,2),'--s', ...
    'LineWidth',3,'MarkerSize',6);

xlabel('Vaccination coverage, q');
ylabel('Largest component fraction, P(q)');

title('Regular square lattice');

legend('Random vaccination','Targeted vaccination', ...
    'Location','best');

ylim([0 1]);
xlim([0 0.9]);
grid on;
set(gca,'FontSize',24);


% RANDOM NETWORK

subplot(1,2,2);

plot(q_values,erMean(:,1),'-o', ...
    'LineWidth',3,'MarkerSize',6);

hold on;

plot(q_values,erMean(:,2),'--s', ...
    'LineWidth',3,'MarkerSize',6);

xlabel('Vaccination coverage, q');
ylabel('Largest component fraction, P(q)');

title('Erdos-Renyi random network');

legend('Random vaccination','Targeted vaccination', ...
    'Location','best');

ylim([0 1]);
xlim([0 0.9]);
grid on;
set(gca,'FontSize',24);




%% 7. SAVE RESULTS

save('medical_percolation_results.mat', ...
    'q_values','latticeResults','erResults', ...
    'latticeMean','erMean');

fprintf('\nInvestigation completed successfully.\n');


%% FUNCTIONS
% All functions are included below so that the script
% can be run without separate MATLAB files.


function A = makePeriodicLattice(L)

    % Create a periodic square lattice.
    % Each node has four neighbours.

    N = L^2;

    A = sparse(N,N);

    nodes = reshape(1:N,L,L);

    for i = 1:L
        for j = 1:L

            u = nodes(i,j);

            % Right neighbour (periodic boundary)
            v = nodes(i,mod(j,L)+1);

            % Lower neighbour (periodic boundary)
            w = nodes(mod(i,L)+1,j);

            A(u,v) = 1;
            A(v,u) = 1;

            A(u,w) = 1;
            A(w,u) = 1;

        end
    end

end


function A = makeERNetwork(N,r)

    % Generate an Erdos-Renyi random network.
    % Each possible pair of nodes is connected
    % independently with probability r.

    A = sparse(triu(rand(N)<r,1));

    % Make the adjacency matrix symmetric
    A = A + A';

end


function P = largestComponentFraction(A,order,q)

    % Remove the required proportion of nodes
    % according to the vaccination order.

    N = size(A,1);

    nVaccinated = round(q*N);

    remainingNodes = order(nVaccinated+1:end);

    % Handle the case where all nodes are removed
    if isempty(remainingNodes)

        P = 0;
        return;

    end

    % Construct the remaining network
    remainingA = A(remainingNodes,remainingNodes);

    G = graph(remainingA);

    % Identify connected components
    componentLabels = conncomp(G);

    % Find the size of each component
    componentSizes = accumarray(componentLabels(:),1);

    % Largest component divided by original population
    P = max(componentSizes)/N;

end

