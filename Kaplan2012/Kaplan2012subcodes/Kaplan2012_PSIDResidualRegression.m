function [meanProfile, residuals, info] = Kaplan2012_PSIDResidualRegression(panel, depvarName, opts)
% First-stage residual regression for Kaplan (2012)'s PSID-sourced
% moments. Following pg 478 of the paper: weighted OLS of the (log of
% the) dependent variable on a full set of experience dummies, four
% education-bucket dummies interacted with year dummies, and a race
% dummy. Mean life-cycle profile = experience-dummy coefficients;
% residuals feed the second-moment construction downstream.
%
% Inputs
%   panel        the flattened PSIDpanel struct after all sample
%                restrictions have been applied. Required fields:
%                  .(depvarName)           N x 1 dependent-variable series
%                  .potentialworkexp       N x 1 potential experience
%                  .year                   N x 1 calendar year
%                  .educbucket             N x 1 in {1,2,3,4}
%                  .iswhite                N x 1 in {0,1}
%                  .weight                 N x 1 family weight (>0 valid)
%   depvarName   string, name of the LHS variable field in `panel`
%   opts         optional struct:
%                  .expRange       experience cells to keep (default 3:38)
%                  .logTransform   apply log() to depvar (default true)
%                  .minObsPerCell  drop rows outside cells with fewer than
%                                  this many rows (default 30)
%                  .verbose        0/1, one summary line (default 0)
%
% Outputs
%   meanProfile  1 x length(opts.expRange) row vector: the experience-
%                dummy coefficients re-centered by the weighted sample
%                mean of the educ x year + race effects, i.e. the
%                POPULATION-AVERAGE level of the (log) outcome by
%                experience with covariates at sample means. Invariant to
%                the dropped reference category (see the re-centering
%                note in the code).
%   residuals    N x 1 vector of raw residuals aligned to the input rows.
%                NaN wherever the row was dropped by the valid-data mask
%                (missing data, out-of-range experience, non-positive
%                weight, non-finite log outcome).
%   info         diagnostic struct with fields nObs, nDropped, rmse, and
%                a copy of the effective options used.
%
% Regression design (rows = kept obs, columns as follows):
%   1..K              experience dummies (K = numel(opts.expRange))
%   K+1..K+M          education-bucket x year dummies (education has 4
%                     buckets, T = number of distinct years remaining
%                     after the valid-data filter). Empty bucket-year
%                     cells are dropped, and the last non-empty cell is
%                     dropped as the reference category to break
%                     collinearity with the experience block, so
%                     M <= 4*T - 1.
%   last              race dummy (iswhite; 1 if head is coded white in
%                     PSID, 0 otherwise)
%
% Design matrix is built via sparse indicators, so the ~44k x ~170 system
% solves in a second or two per variable.

if nargin<3 || isempty(opts), opts = struct(); end
if ~isfield(opts,'expRange'),      opts.expRange     = 3:38;  end
if ~isfield(opts,'logTransform'),  opts.logTransform = true;  end
if ~isfield(opts,'minObsPerCell'), opts.minObsPerCell= 30;    end
if ~isfield(opts,'verbose'),       opts.verbose      = 0;     end

if ~isfield(panel, depvarName)
    error('Kaplan2012_PSIDResidualRegression: panel has no field ''%s''', depvarName);
end

y_raw   = panel.(depvarName)(:);
expVal  = panel.potentialworkexp(:);
yearVal = panel.year(:);
educ    = panel.educbucket(:);
iswhite = panel.iswhite(:);
weight  = panel.weight(:);
nRowsIn = numel(y_raw);

% Log the dep var if asked. Non-positive values become -Inf then NaN via
% the valid-data filter below (log wealth in particular can pick this up).
if opts.logTransform
    y = log(y_raw);
    y(imag(y)~=0 | ~isfinite(y)) = NaN;
else
    y = y_raw;
end

% Master valid-data mask. Drop rows with any missing regressor input,
% non-positive weight, out-of-range experience.
valid = ~isnan(y) & ~isnan(expVal) & ~isnan(educ) & ~isnan(iswhite) ...
      & ~isnan(weight) & weight > 0 & ismember(expVal, opts.expRange);

% Also drop rows sitting in near-empty experience cells (the regression
% would still identify but the coefficients get noisy).
[expCounts, ~] = histcounts(expVal(valid), [opts.expRange, opts.expRange(end)+1]);
keepCells = opts.expRange(expCounts >= opts.minObsPerCell);
valid = valid & ismember(expVal, keepCells);

nObs = nnz(valid);
if nObs < 200
    warning('Kaplan2012_PSIDResidualRegression: only %d obs for %s; returning NaN profile', nObs, depvarName);
    meanProfile = nan(1, numel(opts.expRange));
    residuals   = nan(nRowsIn, 1);
    info = struct('nObs', nObs, 'nDropped', nRowsIn - nObs, 'rmse', NaN, 'opts', opts);
    return
end

%% Build the design matrix
ys     = y(valid);
es     = expVal(valid);
yr     = yearVal(valid);
ed     = educ(valid);
wh     = iswhite(valid);
w      = weight(valid);

% Experience-dummy block: one column per experience cell in opts.expRange
[~, expIdx] = ismember(es, opts.expRange);
nExp = numel(opts.expRange);
Xexp = sparse(1:nObs, expIdx, 1, nObs, nExp);

% Education x year dummies. Enumerate unique years present.
uniqueYears = unique(yr);
nYr = numel(uniqueYears);
[~, yrIdx] = ismember(yr, uniqueYears);
combIdx = (ed - 1) * nYr + yrIdx;                       % 1..4*nYr
Xedyr   = sparse(1:nObs, combIdx, 1, nObs, 4 * nYr);

% Race dummy
Xrace = wh;

% Two rank hazards in the educ-year block:
%   (a) empty cells — a bucket-year combination with no obs is an all-zero
%       column;
%   (b) the dummy trap — experience dummies span all rows and the educ-year
%       dummies sum to 1 for every row, so one educ-year column must be
%       dropped as the reference category.
% Dropping a *fixed* column for (b) is not enough: if that cell happens to
% be empty, the trap survives and backslash returns an arbitrary basic
% solution, i.e. the level split between the experience profile and the
% educ-year effects becomes indeterminate. So drop all empty columns AND
% use the last NON-empty column as the reference.
nonEmpty = find(any(Xedyr ~= 0, 1));
keptEdyrCells = nonEmpty(1:end-1);
Xedyr    = Xedyr(:, keptEdyrCells);

X = [Xexp, Xedyr, Xrace];

% Human-readable labels for each design column, used to report any
% dependent columns that get dropped below.
colLabels = cell(1, size(X,2));
for kk = 1:nExp
    colLabels{kk} = sprintf('exp%d', opts.expRange(kk));
end
for kk = 1:numel(keptEdyrCells)
    cellId = keptEdyrCells(kk);
    edB    = floor((cellId-1)/nYr) + 1;
    yrB    = uniqueYears(mod(cellId-1, nYr) + 1);
    colLabels{nExp+kk} = sprintf('ed%dxY%d', edB, yrB);
end
colLabels{end} = 'race';

%% Weighted OLS: min_b sum_i w_i * (y_i - X_i b)^2
% Solve via the sqrt-weighted normal system so beta stays interpretable
% without having to form X'WX explicitly.
sw = sqrt(w);
Xw = X .* sw;
yw = ys .* sw;

% Guard against any remaining exact linear dependence in the design (the
% reference-cell drop above handles the standard dummy trap, but e.g. a
% race dummy that is constant in the kept sample, or a disconnected
% experience/educ-year incidence structure, still leaves backslash free to
% pick an arbitrary basic solution — which would make the level of the
% experience profile indeterminate). One known case: minObsPerCell drops
% the ROWS of thin experience cells but Xexp keeps all nExp COLUMNS, so an
% under-populated experience cell is an all-zero column. Unpivoted QR
% flags all-zero columns and any column exactly dependent on the columns
% BEFORE it (the experience block comes first, so populated experience
% columns are never the ones dropped). Dropped columns get coefficient 0
% (they are redundant, so fitted values and residuals are unaffected) and
% are reported so the cause can be inspected; empty experience cells are
% additionally set to NaN in meanProfile below.
[~, R] = qr(full(Xw), 0);
dR   = abs(diag(R));
tolr = max(size(Xw)) * eps(max(dR));
dep  = (dR < tolr)';
if any(dep)
    fprintf('  %-16s : dropping %d dependent design column(s): %s\n', ...
        depvarName, nnz(dep), strjoin(colLabels(dep), ', '));
    beta = zeros(size(X,2), 1);
    beta(~dep) = Xw(:, ~dep) \ yw;
else
    beta = Xw \ yw;
end

%% Residuals and rmse
yhat  = X * beta;
resid = ys - yhat;
rmse  = sqrt(sum(w .* resid.^2) / sum(w));

%% Assemble outputs
% Re-centering: with a dropped reference category, the raw experience
% coefficients are the profile level FOR THE REFERENCE educ-year cell
% (race=0), so the profile's level (i) depends on an arbitrary reference
% choice and (ii) inherits that single thin cell's estimation noise as a
% common level shift -- which showed up as implausibly wide bootstrap
% bands on the level profiles (vs Kaplan's tight bands). Adding the
% weighted sample mean of the estimated educ-year + race effects makes
% the experience coefficients POPULATION-AVERAGE levels (covariates at
% sample means), invariant to the reference choice. Residuals, and hence
% all second moments, are unchanged; pure-slope uses (e.g. the CEX
% consumption profile, normalized at experience 3) are also unchanged.
covShift = sum(w .* (X(:, nExp+1:end) * beta(nExp+1:end))) / sum(w);

meanProfile = nan(1, nExp);
meanProfile(1:nExp) = beta(1:nExp) + covShift;    % all K exp coefficients, population-centered
% Experience cells excluded by minObsPerCell have an all-zero design
% column; their coefficient is a meaningless 0, so report NaN instead.
meanProfile(~ismember(opts.expRange, keepCells)) = NaN;

residuals = nan(nRowsIn, 1);
residuals(valid) = resid;

info = struct('nObs', nObs, 'nDropped', nRowsIn - nObs, 'rmse', rmse, 'opts', opts);

if opts.verbose
    fprintf('  %-16s : %6d obs, rmse=%.3f\n', depvarName, nObs, rmse);
end

end
