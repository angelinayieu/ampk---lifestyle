%% search_optimal_lifestyle.m
% Grid search and ranking for Diet × Exercise using the AMPK–mTOR model.
% Assumes dR2.m, modelParameters.txt, and your y0/indices are in the path.

clc; clear;

%% 1) Define levels and model scalings (ensure equal lengths)
% Diet modulates insulin receptor drive (V_IR)
diet_levels = {'very_low','low','medium','high','very_high'};
diet_scale  = [0.30      , 0.40 , 1.00   , 1.60 , 2.00     ];
assert(numel(diet_levels)==numel(diet_scale), ...
    'diet_levels and diet_scale must have the same length.');

% Exercise modulates effective AMPK activity (AMPK_total)
% Five categories match the five scalings below.
exercise_levels = {'sedentary','light','moderate','active','athletic'};
exercise_scale  = [0.20       , 0.50  , 1.00     , 2.00  , 3.00     ];
assert(numel(exercise_levels)==numel(exercise_scale), ...
    'exercise_levels and exercise_scale must have the same length.');

%% 2) Load baseline model, initial conditions, and indices
param_base = importdata('modelParameters.txt');

% Initial conditions (copy from your working simulate_lifestyle.m)
y0 = [25.26788866889832, 4.72131131169188, 17.9912573179188, ...
      10.4134176696683, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];

% Simulation horizon and indices
tspan       = 0:0.5:1000;   % long enough to reach late-time regime
IDX_pmTORC1 = 9;
IDX_pmTORC2 = 4;
IDX_VIR     = 5;  % diet axis → insulin receptor drive
IDX_AMPK_T  = 2;  % exercise axis → AMPK effective activity

%% 3) Optional practical constraints (not enforced unless you add mappings)
% Example placeholders for future numeric mapping logic:
% max_ex_minutes = 450;
% min_glycemic_load = 5;

%% 4) Full grid simulation
ni = numel(diet_levels);
nj = numel(exercise_levels);

Sgrid = nan(ni, nj);     % pathway load (lower = better)
Combos(ni*nj) = struct('diet','', 'exercise','', ...
                       'diet_scale',nan, 'exercise_scale',nan, ...
                       'S',nan, 'LifestyleIndex',nan);

k = 1;
for i = 1:ni
    for j = 1:nj

        % Scale parameters
        param = param_base;
        param(IDX_VIR)    = diet_scale(i)     * param_base(IDX_VIR);
        param(IDX_AMPK_T) = exercise_scale(j) * param_base(IDX_AMPK_T);

        % Simulate
        [t, y] = ode23s(@(tt,yy) dR2(tt, yy, param), tspan, y0);

        % Late-time mean of pmTORC1 + pmTORC2
        win = t > (t(end) - 200);
        S   = mean(y(win,IDX_pmTORC1) + y(win,IDX_pmTORC2));

        Sgrid(i,j) = S;

        % Store combo
        Combos(k).diet           = diet_levels{i};
        Combos(k).exercise       = exercise_levels{j};
        Combos(k).diet_scale     = diet_scale(i);
        Combos(k).exercise_scale = exercise_scale(j);
        Combos(k).S              = S;
        k = k + 1;
    end
end

%% 5) Normalization → Lifestyle Index (higher = healthier)
Smin = min(Sgrid(:));
Smax = max(Sgrid(:));
Lgrid = 1 - (Sgrid - Smin) ./ max(Smax - Smin, eps);  % avoid divide by zero

% Attach Lifestyle Index to each combo for ranking if desired
for k = 1:numel(Combos)
    Combos(k).LifestyleIndex = 1 - (Combos(k).S - Smin) / max(Smax - Smin, eps);
end

%% 6) Ranking (ascending S_Pathway)
[~, ord] = sort([Combos.S], 'ascend');
Combos   = Combos(ord);

% Report best and top-5
best = Combos(1);
fprintf('Best combination found:\n');
fprintf(' Diet     = %s (scale = %.2f)\n', best.diet, best.diet_scale);
fprintf(' Exercise = %s (scale = %.2f)\n', best.exercise, best.exercise_scale);
fprintf(' S_Pathway = %.4f | LifestyleIndex = %.3f\n\n', best.S, best.LifestyleIndex);

fprintf('Top 5 combinations (lowest S_Pathway):\n');
topN = min(5, numel(Combos));
for k = 1:topN
    c = Combos(k);
    fprintf('%d) Diet=%s (%.2f), Exercise=%s (%.2f) → S=%.4f | L=%.3f\n', ...
        k, c.diet, c.diet_scale, c.exercise, c.exercise_scale, c.S, c.LifestyleIndex);
end

%% 7) Visualization
figure('Name','S\_Pathway across Diet × Exercise grid');
imagesc(Sgrid);
colorbar;
set(gca,'XTick',1:nj,'XTickLabel',exercise_levels, ...
        'YTick',1:ni,'YTickLabel',diet_levels, 'YDir','normal');
xlabel('Exercise level');
ylabel('Diet level');
title('Pathway load S\_Pathway (lower = better)');

figure('Name','Lifestyle Index across Diet × Exercise grid');
imagesc(Lgrid);
colorbar;
set(gca,'XTick',1:nj,'XTickLabel',exercise_levels, ...
        'YTick',1:ni,'YTickLabel',diet_levels, 'YDir','normal');
xlabel('Exercise level');
ylabel('Diet level');
title('Lifestyle Index (higher = healthier)');
