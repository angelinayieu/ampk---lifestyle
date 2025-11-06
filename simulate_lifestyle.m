%% simulate_lifestyle.m
% Lifestyle-modulated simulations for the AMPK–mTOR model
% Uses dR2.m from the AMPK-mixed-blessing-effect repository.

clc; clear;

%% 1. Load baseline parameters and initial conditions

% Parameters (column vector) – same call as in authors' scripts
param = importdata('modelParameters.txt');

% Initial conditions: copied from simulate_model_oscillation.m
y0 = [25.26788866889832, 4.72131131169188, 17.9912573179188, ...
      10.4134176696683, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0];

% Time span (hours)
tspan = 0:0.5:1000;   % long enough to reach steady / limit-cycle regime

%% 2. Indices for states and parameters

% State indices (columns of y / answer)
IDX_pmTORC1 = 9;   % pmTORC1 (from simulate_model_oscillation.m)
IDX_pmTORC2 = 4;   % pmTORC2 (used earlier with sensible behavior)

% Parameter indices (entries in param)
% From scan_param_effects:
%   - param(5): increasing raises S_Pathway strongly → insulin / V_IR
%   - param(2): increasing lowers S_Pathway strongly → effective AMPK
IDX_VIR    = 5;    % diet / insulin receptor activation
IDX_AMPK_T = 2;    % exercise / effective AMPK activity

%% 3. Lifestyle levels

diet_levels     = {'low','medium','high'};     % insulin / nutrient load
exercise_levels = {'low','medium','high'};     % AMPK activity

results = struct;

%% 4. Simulate all 3 x 3 lifestyle combinations

for i = 1:numel(diet_levels)
    for j = 1:numel(exercise_levels)

        diet     = diet_levels{i};
        exercise = exercise_levels{j};

        % Start from baseline parameters each time
        param_mod = param;

        % Lifestyle → parameters
        param_mod = set_V_IR_from_diet(param_mod, diet, IDX_VIR);
        param_mod = set_AMPK_from_exercise(param_mod, exercise, IDX_AMPK_T);

        % Solve ODE
        [t, y] = ode23s(@(t,y) dR2(t, y, param_mod), tspan, y0);

        pmTORC1 = y(:, IDX_pmTORC1);
        pmTORC2 = y(:, IDX_pmTORC2);

        % Pathway load averaged over last 200 h
        window    = t > (max(t) - 200);
        S_Pathway = mean(pmTORC1(window) + pmTORC2(window));

        % Store results
        key = sprintf('%s_%s', diet, exercise);
        results.(key).diet      = diet;
        results.(key).exercise  = exercise;
        results.(key).t         = t;
        results.(key).pmTORC1   = pmTORC1;
        results.(key).pmTORC2   = pmTORC2;
        results.(key).S_Pathway = S_Pathway;

    end
end

% Expose results to base workspace
assignin('base','results',results);

%% 5. Build S_Pathway matrix and normalized indices

Smat = zeros(3,3);
for i = 1:3
    for j = 1:3
        key = sprintf('%s_%s', diet_levels{i}, exercise_levels{j});
        Smat(i,j) = results.(key).S_Pathway;
    end
end

disp('S_Pathway matrix (rows: diet low→high, cols: exercise low→high):');
disp(Smat);

% Normalize to [0,1] where 0 = lowest load, 1 = highest load
Smin = min(Smat(:));
Smax = max(Smat(:));
Snorm = (Smat - Smin) ./ (Smax - Smin);
disp('Normalized Pathway Load Index (0 = lowest load, 1 = highest load):');
disp(Snorm);

% Invert to a "healthy" index: higher = healthier (lower pathway load)
Lifestyle_Index = 1 - Snorm;
disp('Lifestyle Index (1 = healthiest, 0 = least healthy):');
disp(Lifestyle_Index);

%% 5b. Synergy calculation for improving from baseline (med/med) to low/high

% Rows: diet  (1=low, 2=medium, 3=high)
% Cols: exercise (1=low, 2=medium, 3=high)
S_baseline  = Smat(2,2);  % medium diet, medium exercise
S_diet_only = Smat(1,2);  % low diet, medium exercise
S_ex_only   = Smat(2,3);  % medium diet, high exercise
S_both      = Smat(1,3);  % low diet, high exercise

Synergy = (S_diet_only + S_ex_only - S_both) / S_baseline;

disp('--- Synergy calculation (medium/medium → low/high) ---');
fprintf('S_baseline   = %.4f\n', S_baseline);
fprintf('S_diet_only  = %.4f\n', S_diet_only);
fprintf('S_ex_only    = %.4f\n', S_ex_only);
fprintf('S_both       = %.4f\n', S_both);
fprintf('Synergy index = %.4f\n', Synergy);

%% 6. Plot heatmaps: pathway load and healthy index

figure;
subplot(1,2,1);
imagesc(Smat);
colorbar;
set(gca,'XTick',1:3,'XTickLabel',exercise_levels,...
        'YTick',1:3,'YTickLabel',diet_levels,...
        'YDir','normal');
xlabel('Exercise level');
ylabel('Diet level');
title('Pathway load S\_Pathway (higher = more stress)');

subplot(1,2,2);
imagesc(Lifestyle_Index);
colorbar;
set(gca,'XTick',1:3,'XTickLabel',exercise_levels,...
        'YTick',1:3,'YTickLabel',diet_levels,...
        'YDir','normal');
xlabel('Exercise level');
ylabel('Diet level');
title('Lifestyle Index (higher = healthier)');

%% -------- Helper functions --------

function param_out = set_V_IR_from_diet(param_in, diet_level, IDX_VIR)
    param_out = param_in;
    base = param_in(IDX_VIR);

    switch lower(diet_level)
        case 'low'      % low insulin / fasting
            param_out(IDX_VIR) = 0.4 * base;
        case 'medium'   % baseline
            param_out(IDX_VIR) = 1.0 * base;
        case 'high'     % high insulin / overnutrition
            param_out(IDX_VIR) = 1.8 * base;
        otherwise
            error('Unknown diet level: %s', diet_level);
    end
end

function param_out = set_AMPK_from_exercise(param_in, exercise_level, IDX_AMPK_T)
    param_out = param_in;
    base = param_in(IDX_AMPK_T);

    switch lower(exercise_level)
        case 'low'      % sedentary → low AMPK → high S_Pathway
            param_out(IDX_AMPK_T) = 0.3 * base;
        case 'medium'   % meets guidelines
            param_out(IDX_AMPK_T) = 1.0 * base;
        case 'high'     % trained / high activity → high AMPK → low S_Pathway
            param_out(IDX_AMPK_T) = 3.0 * base;
        otherwise
            error('Unknown exercise level: %s', exercise_level);
    end
end
