%% search_lifestyle_BMI_simple.m
% Diet × Exercise × BMI search for AMPK–mTOR model
% with BMI scaling, synergy, sensitivity, and export.
% No parfor, no nested functions.

clc; clear;

%% ===== 1) Configuration =====
use_exponential_BMI_scaling = true;   % true = exponential, false = linear
run_sensitivity             = false;  % set true if you want ±20% alpha/beta MC
N_mc                        = 10;     % number of MC samples if run_sensitivity = true
export_results              = true;   % save .mat and .csv

% BMI scaling parameters
BMI_ref        = 22;
alpha_nominal  = 0.03;
beta_nominal   = 0.05;
VIR_max_factor = 2.5;   % cap for insulin drive
AMPK_min_factor = 0.4;  % floor for AMPK

BMI_vals = [20 25 30 35];   % lean → obese

% Lifestyle levels
diet_levels = {'very_low','low','medium','high','very_high'};
diet_scale  = [0.30      , 0.40 , 1.00   , 1.60 , 2.00];

exercise_levels = {'sedentary','light','moderate','active','athletic'};
exercise_scale  = [0.20       , 0.50  , 1.00     , 2.00  , 3.00];

ni = numel(diet_levels);
nj = numel(exercise_levels);
nk = numel(BMI_vals);

%% ===== 2) Load model and indices =====
param_base = importdata('modelParameters.txt');

% Initial conditions (same as in simulate_lifestyle.m)
y0 = [25.26788866889832, 4.72131131169188, 17.9912573179188, ...
      10.4134176696683, zeros(1,16)];   % 20 elements total

tspan       = 0:0.5:1000;
IDX_pmTORC1 = 9;
IDX_pmTORC2 = 4;
IDX_VIR     = 5;
IDX_AMPK_T  = 2;

%% ===== 3) Sensitivity setup for alpha/beta =====
if run_sensitivity
    alpha_vec = linspace(0.8*alpha_nominal, 1.2*alpha_nominal, N_mc);
    beta_vec  = linspace(0.8*beta_nominal , 1.2*beta_nominal , N_mc);
else
    alpha_vec = alpha_nominal;
    beta_vec  = beta_nominal;
end

n_runs = numel(alpha_vec);
results(n_runs) = struct();   % preallocate struct array

%% ===== 4) Main Monte-Carlo loop =====
for mc = 1:n_runs
    alpha = alpha_vec(mc);
    beta  = beta_vec(mc);

    % 4.1 Compute Sgrid for this (alpha,beta)
    Sgrid = nan(ni, nj, nk);

    for k = 1:nk
        B = BMI_vals(k);

        % BMI scaling factors for this BMI
        [BMI_factor_VIR, BMI_factor_AMPK] = bmi_scaling_simple( ...
            B, BMI_ref, alpha, beta, use_exponential_BMI_scaling, ...
            VIR_max_factor, AMPK_min_factor);

        for i = 1:ni
            for j = 1:nj
                param = param_base;

                % Apply BMI baseline factors and lifestyle multipliers
                param(IDX_VIR)    = param_base(IDX_VIR)    * BMI_factor_VIR  * diet_scale(i);
                param(IDX_AMPK_T) = param_base(IDX_AMPK_T) * BMI_factor_AMPK * exercise_scale(j);

                % Solve ODE
                [t, y] = ode23s(@(tt,yy) dR2(tt,yy,param), tspan, y0);

                % Late-time average of pmTORC1 + pmTORC2
                win = t > (t(end) - 200);
                Sgrid(i,j,k) = mean(y(win,IDX_pmTORC1) + y(win,IDX_pmTORC2));
            end
        end
    end

    % 4.2 Lifestyle Index (local & global)
    Lgrid_local  = nan(size(Sgrid));
    for k = 1:nk
        Sl = Sgrid(:,:,k);
        Smin = min(Sl(:));
        Smax = max(Sl(:));
        Lgrid_local(:,:,k) = 1 - (Sl - Smin) ./ max(Smax - Smin, eps);
    end

    Smin_all = min(Sgrid(:));
    Smax_all = max(Sgrid(:));
    Lgrid_global = 1 - (Sgrid - Smin_all) ./ max(Smax_all - Smin_all, eps);

    % 4.3 Synergy matrix per BMI
    % baseline = medium diet (3), moderate exercise (3)
    % low diet index = 2, high exercise index = 4 etc.
    Synergy_BMI = nan(ni, nj, nk);
    for k = 1:nk
        for i_low = 1:ni-1
            for j_high = 2:nj
                S_baseline = Sgrid(3,3,k) + eps;
                S_dietonly = Sgrid(i_low,3,k);
                S_exonly   = Sgrid(3,j_high,k);
                S_both     = Sgrid(i_low,j_high,k);
                Synergy_BMI(i_low,j_high,k) = ...
                    (S_dietonly + S_exonly - S_both) / S_baseline;
            end
        end
    end

    % 4.4 Store this run
    results(mc).alpha        = alpha;
    results(mc).beta         = beta;
    results(mc).Sgrid        = Sgrid;
    results(mc).Lgrid_local  = Lgrid_local;
    results(mc).Lgrid_global = Lgrid_global;
    results(mc).Synergy_BMI  = Synergy_BMI;
end

fprintf('Finished %d run(s) of BMI × lifestyle grid.\n', n_runs);

%% ===== 5) Aggregate mean ± SD across runs =====
if run_sensitivity
    all_S = cat(4, results.Sgrid);
    S_mean = mean(all_S, 4);
    S_std  = std(all_S,  0, 4);
else
    S_mean = results(1).Sgrid;
    S_std  = zeros(size(S_mean));
end

%% ===== 6) Simple reporting: best combination per BMI (using S_mean) =====
for k = 1:nk
    Sl = S_mean(:,:,k);
    [Smin_k, idx_flat] = min(Sl(:));
    [i_min, j_min] = ind2sub([ni nj], idx_flat);

    fprintf('BMI = %2.0f: best = Diet=%s (scale=%.2f), Exercise=%s (scale=%.2f), Smin=%.4f\n', ...
        BMI_vals(k), ...
        diet_levels{i_min}, diet_scale(i_min), ...
        exercise_levels{j_min}, exercise_scale(j_min), ...
        Smin_k);
end

%% ===== 7) Export results for paper =====
if export_results
    save('BMI_Lifestyle_Results_simple.mat', ...
         'results','S_mean','S_std', ...
         'BMI_vals','diet_levels','diet_scale', ...
         'exercise_levels','exercise_scale');

    % Example: export mean S for BMI = 20 to CSV for plotting
    writematrix(S_mean(:,:,1), 'S_mean_BMI20.csv');
    fprintf('Saved BMI_Lifestyle_Results_simple.mat and S_mean_BMI20.csv\n');
end

%% ===== 8) (Optional) quick visualization: local Lifestyle Index per BMI =====
figure('Name','Lifestyle Index (local) across BMI');
for k = 1:nk
    subplot(2,2,k);
    imagesc(results(end).Lgrid_local(:,:,k)); % last run
    colorbar;
    set(gca,'XTick',1:nj,'XTickLabel',exercise_levels, ...
            'YTick',1:ni,'YTickLabel',diet_levels, ...
            'YDir','normal');
    xlabel('Exercise level'); ylabel('Diet level');
    title(sprintf('BMI = %d', BMI_vals(k)));
end
sgtitle('Lifestyle Index (higher = healthier), local normalization');

%% ===== Local function for BMI scaling =====
function [VIR_factor, AMPK_factor] = bmi_scaling_simple( ...
    B, BMI_ref, alpha, beta, use_exp, VIR_cap, AMPK_cap)

    if B <= BMI_ref
        VIR_factor  = 1.0;
        AMPK_factor = 1.0;
        return;
    end

    if use_exp
        VIR_factor  = exp(alpha * (B - BMI_ref));
        AMPK_factor = exp(-beta * (B - BMI_ref));
    else
        VIR_factor  = 1 + alpha * (B - BMI_ref);
        AMPK_factor = 1 ./ (1 + beta * (B - BMI_ref));
    end

    VIR_factor  = min(VIR_factor,  VIR_cap);
    AMPK_factor = max(AMPK_factor, AMPK_cap);
end