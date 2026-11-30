function [TargetMoments_PSID, resWage] = Kaplan2012_PSIDMomentsFromPanel(PSIDpanel, opts)
% Build the PSID-sourced target moments from the (restricted-sample)
% PSIDpanel struct. Factored out of Kaplan2012_EmpiricalMoments_PSID so
% the same moment assembly can be run per bootstrap draw
% (Kaplan2012_BootstrapMoments): a cluster-bootstrap draw is implemented
% by multiplying PSIDpanel.weight by the cluster draw counts, and every
% moment below is weight-based, so nothing else needs to change.
%
% Structure:
%   Step 1  first-stage residual regression per LHS variable
%           (Kaplan2012_PSIDResidualRegression)
%   Step 2  mean life-cycle profiles from experience-dummy coefficients
%   Step 3  variance profiles from within-experience residual variance
%   Step 4  autocovariance profiles (approximate person tracking:
%           hhidentifier + age consistency)
%   Step 5  cross-covariance moments (wealth x wage, wealth x hours)
%   Step 6  wealth-distribution age-conditional Lorenz + Gini + pooled
%
% Field names follow the VFI Toolkit's TargetMoments convention:
%   AgeConditionalStats.<FnsToEvaluateName>.<StatName>
% where <FnsToEvaluateName> matches Kaplan2012.m's FnsToEvaluate block
% (pretaxearnings, hoursworked, wage, Assets).
%
% Outputs: TargetMoments_PSID, and resWage (the first-stage log-wage
% residuals, needed by the initial-wealth fit in Step 7 of the caller).

if nargin<2 || isempty(opts), opts = struct(); end
if ~isfield(opts,'verbose'), opts.verbose = 1; end
if ~isfield(opts,'useSurveyWeights'), opts.useSurveyWeights = 0; end
if ~isfield(opts,'cohortEffects'), opts.cohortEffects = 0; end

% useSurveyWeights = 0 (default, Kaplan-faithful): moments are UNWEIGHTED
% averages -- Kaplan's Appendix B eq (11) is a plain (1/n)*sum, survey
% weights appear in his paper only for the CPS, and the SRC subsample is
% an equal-probability design. Implemented by replacing the weight with a
% 0/1 validity indicator (rows with missing/nonpositive weight stay
% excluded). This also shrinks the bootstrap bands ~3x to Kaplan's scale:
% weighted means have effective sample size (sum w)^2/sum(w^2), and the
% dispersed PSID family weights cut that to a fraction of n.
% useSurveyWeights = 1: survey-design-weighted variant (also used by the
% bootstrap, which pre-transforms weights itself and multiplies in the
% cluster draw counts -- transforming here again would destroy them).
if opts.useSurveyWeights==0
    PSIDpanel.weight = double(PSIDpanel.weight > 0);
end

TargetMoments_PSID = struct();

% Model-side geometry (must match Kaplan2012.m)
N_j        = 66;
expRange   = 3:38;                 % Kaplan pg 478 focus range
map        = expRange - 2;         % experience cell -> model age j (exp=3 -> j=1)

%% Cohort effects (Kaplan's Appendix I: his Tables 5 and 6)
% cohortEffects = 0 (default): education x YEAR dummies in the first stage, and the residual second moments
% are plain averages within each experience cell. cohortEffects = 1: education x COHORT dummies (cohort =
% year - experience) in the first stage, and each cohort weighted equally within an experience cell in the
% residual variances and covariances (weights 1/N(t,k), N counting the weight, so a bootstrap draw's
% multiplicities carry through), as in his Appendix C.3 and the Figure 13 cohort profiles. regPanel is the
% panel the first stage sees; wSM is the weight of the residual second moments. Level-based moments
% (autocovariances' person tracking, wealth Lorenz/Gini, p75, fractions) keep the calendar year and weight.
regPanel = PSIDpanel;
wSM = PSIDpanel.weight;
if opts.cohortEffects==1
    regPanel.year = PSIDpanel.year - PSIDpanel.potentialworkexp;
    [~, ~, cellIdx] = unique(PSIDpanel.potentialworkexp*1e4 + regPanel.year);
    cellWeight = accumarray(cellIdx, PSIDpanel.weight);
    wSM = PSIDpanel.weight ./ cellWeight(cellIdx);
end

%% Step 1: run the regression for each of the four LHS variables
regOpts = struct('verbose', opts.verbose, 'expRange', expRange);

[meanIncome, resIncome, ~] = Kaplan2012_PSIDResidualRegression(regPanel, 'real_income',     regOpts);
[meanHours,  resHours,  ~] = Kaplan2012_PSIDResidualRegression(regPanel, 'hoursworked',     regOpts);
[meanWage,   resWage,   ~] = Kaplan2012_PSIDResidualRegression(regPanel, 'real_hourlywage', regOpts);
[meanWealth, resWealth, ~] = Kaplan2012_PSIDResidualRegression(regPanel, 'real_wealth',     regOpts);

%% Steps 2-3: mean profiles and variance profiles for each LHS variable
% Kaplan uses potential experience as the life-cycle variable; the VFI
% Toolkit's AgeConditionalStats are indexed by model age j=1..N_j. We
% place experience-cell k=3..38 into column j=1..36 (working ages 29..64).
% Retirement columns (j=37..66) stay NaN.
varList = { ...
    'real_income'     ,'pretaxearnings', meanIncome, resIncome; ...
    'hoursworked'     ,'hoursworked'   , meanHours , resHours ; ...
    'real_hourlywage' ,'wage'          , meanWage  , resWage  ; ...
    'real_wealth'     ,'Assets'        , meanWealth, resWealth };

for kk = 1:size(varList,1)
    tgtName = varList{kk, 2};
    mProfile = varList{kk, 3};
    residVec = varList{kk, 4};

    % Step 2: mean profile
    m = nan(1, N_j);
    m(map) = mProfile;
    TargetMoments_PSID.AgeConditionalStats.(tgtName).Mean = m;

    % Step 3: variance profile
    v = nan(1, N_j);
    v(map) = variance_by_cell(residVec, PSIDpanel.potentialworkexp, wSM, expRange);
    TargetMoments_PSID.AgeConditionalStats.(tgtName).Variance = v;
end

%% Step 4: autocovariance profiles
% Kaplan uses within-person autocovariance of the (residualised) log
% series as identifying moments for the persistence of shocks.
% Person tracking: hhidentifier + age-consistency (approximate; see
% lag1_autocov_by_cell below and the notes in the caller script).
autocov_income = lag1_autocov_by_cell( ...
    resIncome, PSIDpanel.hhidentifier, PSIDpanel.age_head, PSIDpanel.year, ...
    PSIDpanel.potentialworkexp, PSIDpanel.weight, expRange);
autocov_hours  = lag1_autocov_by_cell( ...
    resHours, PSIDpanel.hhidentifier, PSIDpanel.age_head, PSIDpanel.year, ...
    PSIDpanel.potentialworkexp, PSIDpanel.weight, expRange);
autocov_wage   = lag1_autocov_by_cell( ...
    resWage, PSIDpanel.hhidentifier, PSIDpanel.age_head, PSIDpanel.year, ...
    PSIDpanel.potentialworkexp, PSIDpanel.weight, expRange);
autocov_wealth = lag1_autocov_by_cell( ...
    resWealth, PSIDpanel.hhidentifier, PSIDpanel.age_head, PSIDpanel.year, ...
    PSIDpanel.potentialworkexp, PSIDpanel.weight, expRange);

TargetMoments_PSID.CustomModelStats.pretaxearnings_autocov = mapVecToNj(autocov_income, map, N_j);
TargetMoments_PSID.CustomModelStats.hoursworked_autocov    = mapVecToNj(autocov_hours,  map, N_j);
TargetMoments_PSID.CustomModelStats.wage_autocov           = mapVecToNj(autocov_wage,   map, N_j);
TargetMoments_PSID.CustomModelStats.Assets_autocov         = mapVecToNj(autocov_wealth, map, N_j);

%% Step 5: cross-covariance moments
% Kaplan's identifying moments for the joint distribution of wealth, wages,
% and hours: covariances of the *residualised* series, by experience cell.
cov_ww = nan(1, N_j);
cov_wh = nan(1, N_j);
cov_ww(map) = cov_by_cell(resWealth, resWage,  PSIDpanel.potentialworkexp, wSM, expRange);
cov_wh(map) = cov_by_cell(resWealth, resHours, PSIDpanel.potentialworkexp, wSM, expRange);
TargetMoments_PSID.CustomModelStats.Assets_wage_cov        = cov_ww;
TargetMoments_PSID.CustomModelStats.Assets_hoursworked_cov = cov_wh;

% cov(residual log wage, residual log hours) by experience: one of
% Kaplan's SMM target blocks (MatchCovWageHour in MomentConditions.f90,
% entering as model - (data + err_h) because hours measurement error
% biases the constructed wage covariance downward)
cov_wagehours = nan(1, N_j);
cov_wagehours(map) = cov_by_cell(resWage, resHours, PSIDpanel.potentialworkexp, wSM, expRange);
TargetMoments_PSID.CustomModelStats.wage_hoursworked_cov = cov_wagehours;

%% Step 5d: intensive and extensive margins of hours (Kaplan's Figure 8, untargeted)
% Extensive margin hbar = (52 - weeks unemployed)/52 and intensive margin = usual weekly hours =
% annual hours/(52 - weeks unemployed), both built in Kaplan2012_EmpiricalMoments_PSID. Same first-stage
% residualisation as every other PSID profile; variances and covariance of the residual logs by experience.
[~, resHbar,  ~] = Kaplan2012_PSIDResidualRegression(regPanel, 'hbar',             regOpts);
[~, resUsualH, ~] = Kaplan2012_PSIDResidualRegression(regPanel, 'usualweeklyhours', regOpts);
var_loghbar = nan(1, N_j);
var_loghbar(map) = variance_by_cell(resHbar, PSIDpanel.potentialworkexp, wSM, expRange);
var_logusualh = nan(1, N_j);
var_logusualh(map) = variance_by_cell(resUsualH, PSIDpanel.potentialworkexp, wSM, expRange);
cov_usualh_hbar = nan(1, N_j);
cov_usualh_hbar(map) = cov_by_cell(resUsualH, resHbar, PSIDpanel.potentialworkexp, wSM, expRange);
TargetMoments_PSID.CustomModelStats.loghbar_var              = var_loghbar;
TargetMoments_PSID.CustomModelStats.logusualhours_var        = var_logusualh;
TargetMoments_PSID.CustomModelStats.logusualhours_loghbar_cov = cov_usualh_hbar;

%% Step 5e: weeks unemployed (Kaplan's Figure 4, descriptive)
% Raw weeks unemployed (not residualised), by experience: the fraction with at least one week, and the mean
% and standard deviation of weeks among those with at least one.
wu_frac = nan(1, numel(expRange));
wu_mean = nan(1, numel(expRange));
wu_sd   = nan(1, numel(expRange));
for kk = 1:numel(expRange)
    wumask = PSIDpanel.potentialworkexp == expRange(kk) & ~isnan(PSIDpanel.weeksunemp) & PSIDpanel.weight > 0;
    if nnz(wumask) < 20, continue, end
    wu_frac(kk) = sum(PSIDpanel.weight(wumask & PSIDpanel.weeksunemp>=1)) / sum(PSIDpanel.weight(wumask));
    wuposmask = wumask & PSIDpanel.weeksunemp>=1;
    if nnz(wuposmask) < 20, continue, end
    w_pos = PSIDpanel.weight(wuposmask); x_pos = PSIDpanel.weeksunemp(wuposmask);
    wu_mean(kk) = sum(w_pos .* x_pos) / sum(w_pos);
    wu_sd(kk)   = sqrt(sum(w_pos .* (x_pos - wu_mean(kk)).^2) / sum(w_pos));
end
TargetMoments_PSID.CustomModelStats.weeksunemp_fracpos = mapVecToNj(wu_frac, map, N_j);
TargetMoments_PSID.CustomModelStats.weeksunemp_meanpos = mapVecToNj(wu_mean, map, N_j);
TargetMoments_PSID.CustomModelStats.weeksunemp_sdpos   = mapVecToNj(wu_sd,   map, N_j);

%% Step 5c: p75 of net worth at the final working ages (Kaplan's targetP75K)
% Kaplan's beta-calibration target: the 75th percentile of net worth "at
% final working age (>=36 in data)", expressed as a multiple of the
% average annualized wage (his value: 3.52). In the merged Layer-2/3
% design this is moment #72 of the estimation rather than a calibration
% target. Both pieces follow the prevailing weight convention of this
% function (unweighted under the Kaplan-faithful default, since
% PSIDpanel.weight is a 0/1 indicator by the time we get here).
Hendow = 5200;
awMask = ~isnan(PSIDpanel.real_hourlywage) & PSIDpanel.weight > 0 ...
       & ismember(PSIDpanel.potentialworkexp, 3:38);
avgAnnualizedWage_m = Hendow * sum(PSIDpanel.weight(awMask).*PSIDpanel.real_hourlywage(awMask)) ...
                    / sum(PSIDpanel.weight(awMask));
p75Mask = PSIDpanel.potentialworkexp >= 36 & PSIDpanel.potentialworkexp <= 38 ...
        & ~isnan(PSIDpanel.real_wealth) & PSIDpanel.weight > 0;
[wSort, wIdx] = sort(PSIDpanel.real_wealth(p75Mask));
wWt   = PSIDpanel.weight(p75Mask);
wWt   = wWt(wIdx);
cumWt = cumsum(wWt)/sum(wWt);
p75wealth = interp1([0; cumWt], [wSort(1); wSort], 0.75, 'linear');
TargetMoments_PSID.CustomModelStats.Assets_p75ret = p75wealth / avgAnnualizedWage_m;

if opts.verbose
    fprintf('PSID p75 net worth at exp 36-38 / avg annualized wage = %.2f (Kaplan targetP75K: 3.52; %d obs)\n', ...
            TargetMoments_PSID.CustomModelStats.Assets_p75ret, nnz(p75Mask));
end

%% Step 5b: fraction of households with net worth <= 0, by experience
% Kaplan's Pk0neg -- the ONLY wealth moment in his SMM (the
% MatchZeroNegWealth block of MomentConditions.f90; panel (a) of his
% Figure 9). Weighted share of real_wealth <= 0 (zeros included, matching
% his "zero or negative" convention) within each experience cell; uses
% the LEVEL of wealth, not residuals. The model-side counterpart will be
% a CustomModelStats function (fraction of the age-j distribution with
% assets <= 0) when the estimation is wired up.
fraczeroneg = nan(1, numel(expRange));
for kk = 1:numel(expRange)
    fzmask = PSIDpanel.potentialworkexp == expRange(kk) ...
           & ~isnan(PSIDpanel.real_wealth) & PSIDpanel.weight > 0;
    if nnz(fzmask) < 20, continue, end
    fraczeroneg(kk) = sum(PSIDpanel.weight(fzmask & PSIDpanel.real_wealth<=0)) ...
                    / sum(PSIDpanel.weight(fzmask));
end
TargetMoments_PSID.CustomModelStats.Assets_fraczeroneg = mapVecToNj(fraczeroneg, map, N_j);

%% Step 6: wealth distribution — age-conditional Lorenz and Gini
% Uses the level real_wealth (not residuals), by experience cell. Assets
% get both an age-conditional (matches CPS/hours pattern) *and* a pooled
% AllStats entry (a headline scalar Kaplan reports at the summary level).
nLorenz    = 100;
[lorAssets, giniAssets] = lorenz_gini_by_cell( ...
    PSIDpanel.real_wealth, PSIDpanel.potentialworkexp, PSIDpanel.weight, expRange, nLorenz);

lorMat = nan(nLorenz, N_j);
lorMat(:, map) = lorAssets;
giniVec = nan(1, N_j);
giniVec(map) = giniAssets;

TargetMoments_PSID.AgeConditionalStats.Assets.LorenzCurve = lorMat;
TargetMoments_PSID.AgeConditionalStats.Assets.Gini        = giniVec;

% Pooled headline: full working-age Lorenz + Gini over real_wealth
poolMask = ismember(PSIDpanel.potentialworkexp, expRange) ...
         & ~isnan(PSIDpanel.real_wealth) & PSIDpanel.weight > 0;
if nnz(poolMask) >= 200
    [lorPool, giniPool] = weighted_lorenz_gini( ...
        PSIDpanel.real_wealth(poolMask), PSIDpanel.weight(poolMask), nLorenz);
    TargetMoments_PSID.AllStats.Assets.LorenzCurve = lorPool;
    TargetMoments_PSID.AllStats.Assets.Gini        = giniPool;
end

if opts.verbose
    fprintf('PSID moments built (steps 1-6).\n');
end

end


% ====================================================================
%  Local helpers
% ====================================================================

function v = variance_by_cell(resid, expVal, weight, expRange)
% Weighted variance of `resid` within each experience cell.
v = nan(1, numel(expRange));
for kk = 1:numel(expRange)
    mask = expVal == expRange(kk) & ~isnan(resid) & weight > 0;
    if nnz(mask) < 20, continue, end
    r = resid(mask); w = weight(mask);
    mu = sum(w .* r) / sum(w);
    v(kk) = sum(w .* (r - mu).^2) / sum(w);
end
end

function c = cov_by_cell(res1, res2, expVal, weight, expRange)
% Weighted covariance of two residual series within each experience cell.
c = nan(1, numel(expRange));
for kk = 1:numel(expRange)
    mask = expVal == expRange(kk) & ~isnan(res1) & ~isnan(res2) & weight > 0;
    if nnz(mask) < 20, continue, end
    r1 = res1(mask); r2 = res2(mask); w = weight(mask);
    m1 = sum(w .* r1) / sum(w);
    m2 = sum(w .* r2) / sum(w);
    c(kk) = sum(w .* (r1 - m1) .* (r2 - m2)) / sum(w);
end
end

function [lor, gini] = lorenz_gini_by_cell(y, expVal, weight, expRange, nLorenz)
% Age-conditional Lorenz curves + Gini indices. lor is nLorenz x nCells.
nCells = numel(expRange);
lor  = nan(nLorenz, nCells);
gini = nan(1, nCells);
for kk = 1:nCells
    mask = expVal == expRange(kk) & ~isnan(y) & weight > 0;
    if nnz(mask) < 20, continue, end
    [lor(:, kk), gini(kk)] = weighted_lorenz_gini(y(mask), weight(mask), nLorenz);
end
end

function ac = lag1_autocov_by_cell(resid, hhid, age, yr, expVal, weight, expRange)
% Weighted lag-1 autocovariance of `resid` within-person, aggregated by
% experience cell. "Same person" = same hhidentifier AND age changing in
% step with year (so a split-off with the same 1968 lineage but a
% different age is not paired with the original head).
%
% Handles PSID's mid-panel shift to biennial data by accepting any pair
% where the next observation is 1 OR 2 years later AND the age gap
% matches the year gap.

valid = ~isnan(resid) & ~isnan(hhid) & ~isnan(age) & weight > 0 ...
      & ismember(expVal, expRange);
r = resid(valid); h = hhid(valid); a = age(valid);
y = yr(valid);    e = expVal(valid); w = weight(valid);

% Sort by (hhidentifier, year) so consecutive rows within the same
% lineage are adjacent.
[~, si] = sortrows([h, y]);
r = r(si); h = h(si); a = a(si); y = y(si); e = e(si); w = w(si);

n = numel(r);
if n < 2
    ac = nan(1, numel(expRange));
    return
end

% Row i pairs with row i+1 when: same lineage, year gap in {1,2}, and
% age gap equals year gap. Age gap constraint is what disambiguates the
% physical person from split-offs that share the same 1968 ID.
sameLineage = [h(1:end-1) == h(2:end); false];
yearGap     = [y(2:end) - y(1:end-1);  0];
ageGap      = [a(2:end) - a(1:end-1);  0];
pairMask    = sameLineage & (yearGap == 1 | yearGap == 2) & (ageGap == yearGap);

% Aggregate weighted covariance per experience cell (of the earlier
% observation in the pair)
ac = nan(1, numel(expRange));
for kk = 1:numel(expRange)
    kmask = pairMask & (e == expRange(kk));
    if nnz(kmask) < 20, continue, end
    idx = find(kmask);
    r_t   = r(idx);
    r_tp1 = r(idx + 1);
    w_t   = w(idx);
    mu_t   = sum(w_t .* r_t)   / sum(w_t);
    mu_tp1 = sum(w_t .* r_tp1) / sum(w_t);
    ac(kk) = sum(w_t .* (r_t - mu_t) .* (r_tp1 - mu_tp1)) / sum(w_t);
end
end


function out = mapVecToNj(cellVec, map, N_j)
% Place a per-experience-cell vector into a length-N_j row vector at the
% corresponding model-age columns; retirement cols stay NaN.
out = nan(1, N_j);
out(map) = cellVec;
end


function [lor, gini] = weighted_lorenz_gini(y, w, n)
% Weighted Lorenz curve at n equally-spaced cumulative-population shares
% (1/n .. 1) and the Gini via the trapezoid rule. Sorts once.
[ys, idx] = sort(y(:));
ws = w(idx);
totw = sum(ws);
totx = sum(ys .* ws);
if totw <= 0 || totx == 0
    lor  = nan(n, 1);
    gini = NaN;
    return
end
cumw = cumsum(ws)     / totw;
cumx = cumsum(ys.*ws) / totx;
grid = (1:n)' / n;
lor  = interp1([0; cumw], [0; cumx], grid, 'linear', 'extrap');
gini = 1 - 2 * trapz([0; cumw], [0; cumx]);
end
