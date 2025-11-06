%% scan_param_effects.m
% Scan each parameter to see which ones actually change S_Pathway
clc; clear;

param = importdata('modelParameters.txt');

% copy y0 and indices from simulate_lifestyle.m
y0 = [25.26788866889832, 4.72131131169188, 17.9912573179188, ...
      10.4134176696683, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];

IDX_pmTORC1 = 9;   % same as before
IDX_pmTORC2 = 4;   % same as before (when you know the real one, update it here too)

tspan = 0:0.5:1000;

fprintf('Index\tS_low\tS_high\tRatio_high_low\n');

for k = 1:length(param)
    p_low  = param; p_high = param;
    p_low(k)  = 0.3 * param(k);
    p_high(k) = 3.0 * param(k);

    [t1,y1] = ode23s(@(t,y) dR2(t,y,p_low),  tspan, y0);
    [t2,y2] = ode23s(@(t,y) dR2(t,y,p_high), tspan, y0);

    win1 = t1 > (max(t1) - 200);
    win2 = t2 > (max(t2) - 200);

    S_low  = mean(y1(win1,IDX_pmTORC1) + y1(win1,IDX_pmTORC2));
    S_high = mean(y2(win2,IDX_pmTORC1) + y2(win2,IDX_pmTORC2));

    fprintf('%3d\t%6.3f\t%6.3f\t%6.3f\n', k, S_low, S_high, S_high / max(S_low,1e-6));
end
