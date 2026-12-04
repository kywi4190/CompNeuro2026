% Shared circular-track experiment settings
P.N = 101;
P.p_old = 0.9;
P.p_new = 0.1;

P.etas = [0.05, 0.1, 0.3];
P.gammas = [0.8, 0.9, 0.95];

% Average updates per state
P.nSteps = 3000;
P.nRuns = 5;
P.seed = 2;

P.defaultEta = 0.1;
P.defaultGamma = 0.9;

P.threshold = 0.2;
P.lateFraction = 0.2;