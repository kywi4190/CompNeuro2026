clear; clc; close all;

D = load('results/deterministic_results.mat');
S = load('results/sampled_results.mat');

assert(isequal(D.P,S.P) && isequal(D.n,S.n));

P = D.P;
n = D.n;

iDefault = find(P.etas == P.defaultEta,1);
jDefault = find(P.gammas == P.defaultGamma,1);

colors = [0.10 0.35 0.70;
          0.80 0.35 0.08;
          0.10 0.50 0.32];

fig = figure('Position',[100 100 920 340]);
theme(fig,'light');

tiledlayout(1,2,'TileSpacing','compact','Padding','compact');

%% Panel (a): Low-frequency Fourier mode multipliers

nexttile;
hold on;

% Show modes relevant to the slowest decay
k = 0:min(12,floor(P.N/2));

for j = 1:numel(P.gammas)

    q = D.qAbs(k+1,iDefault,j);

    plot(k,q,'Color',colors(j,:), 'LineWidth',1.6, 'DisplayName',sprintf('\\gamma = %.2f',P.gammas(j)));

    % Constant mode: inactive
    plot(0,q(1),'o','Color',colors(j,:), 'MarkerFaceColor','w', 'HandleVisibility','off');

    % Slowest active mode
    plot(1,q(2),'o','Color',colors(j,:), 'MarkerFaceColor',colors(j,:), 'HandleVisibility','off');

end

xlabel('Fourier mode k');
ylabel('|q_k|');

title('(a) Low-frequency mode multipliers');

legend('Location','best');

xlim([-0.5 k(end)]);

grid on;
set(gca,'FontSize',11);

%% Panel (b): Analytical, numerical and sampled recovery

nexttile;
hold on;

E = D.E_numeric(:,iDefault,jDefault);
Ef = D.E_fourier(:,iDefault,jDefault);

Es = S.E_sampled(:,:,iDefault,jDefault);
Es = mean(Es./Es(1,:),2);

last = min(1000,P.nSteps);

% Show selected numerical points
idx = 1:50:last+1;

plot(n,Ef/Ef(1),'k--','LineWidth',1.8);

plot(n(idx),E(idx)/E(1),'ko','MarkerSize',3.5, 'LineStyle','none','MarkerFaceColor','w');

plot(n,Es,'Color',[0.10 0.35 0.70],'LineWidth',1.6);

yline(P.threshold,'k:','HandleVisibility','off');

xlabel('Iterations / average updates per state');
ylabel('Normalized error');

title('(b) Recovery trajectories');

legend('Exact Fourier','Numerical deterministic', 'Sampled mean','Location','northeast');

xlim([0 last]);
ylim([0 1]);

grid on;
set(gca,'FontSize',11);

%% Export figure

if ~exist('figures','dir')
    mkdir('figures');
end

exportgraphics(fig,'figures/fig4_deterministic.pdf', 'ContentType','vector');
