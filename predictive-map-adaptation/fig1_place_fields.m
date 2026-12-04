clear; clc; close all;

addpath('functions');
parameters;

N = P.N;
gamma = P.defaultGamma;

center = floor(N/2)+1;
x = (1:N)-center;

% Exact successor representations
M0 = exact_sr(ring_transition(N,0.5), gamma);
Mold = exact_sr(ring_transition(N,P.p_old), gamma);
Mnew = exact_sr(ring_transition(N,P.p_new), gamma);

% Plot place fields
fig = figure('Position',[100 100 520 290]);
theme(fig,'light');

hold on;

plot(x,M0(:,center),'k','LineWidth',1.6);

plot(x,Mold(:,center),'Color',[0.75 0.20 0.20], 'LineWidth',1.6);

plot(x,Mnew(:,center),'Color',[0.10 0.35 0.70], 'LineWidth',1.6);

xline(0,'k:','HandleVisibility','off');

xlabel('Position relative to encoded state');
ylabel('SR place field activity');

legend('Unbiased','Right-biased','Left-biased', 'Location','best');

xlim([-30 30]);

grid on;
set(gca,'FontSize',11);

% Export figure
if ~exist('figures','dir')
    mkdir('figures');
end

exportgraphics(fig,'figures/fig1.pdf','ContentType','vector');