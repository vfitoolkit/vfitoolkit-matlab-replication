function InitialWealthParams = Kaplan2012_InitialWealthDist(PSIDpanel, resWage, opts)
% Refit Kaplan (2012)'s initial wealth distribution from our own PSID
% build, rather than transplanting his SetParameters.f90 numbers.
%
% Kaplan (pg 482 + fn 28; Fortran SetParameters.f90 L56-65, Simulate.f90
% L30-60) models age-1 wealth a_i0, conditional on the wage fixed effect
% alpha_i, as a three-part mixture fitted to the PSID net worth of
% households with potential experience 3-5 ("use exper<=5 in data"):
%   - with probability Pk0zero(alpha quintile): the zero-or-negative
%     branch, a_i0 = -exp(N(Elogk0neg, Vlogk0neg)), truncated below at
%     the borrowing limit (collapses to a point mass at 0 when the
%     borrowing limit is 0);
%   - otherwise the positive branch, a_i0 = exp(N(Elogk0pos, Vlogk0pos));
%   - within each branch, log|a_i0| and alpha_i are jointly normal with
%     correlation CORRlogk0a{pos,neg}, implemented via the conditional
%     regression form log|a0| = Elog + alpha*CORR*sqrt(Vlog/varalpha)
%     + N(0, Vlog*(1-CORR^2)).
%
% This function estimates the 9 parameters by weighted method of moments:
%   Pk0zero(q)   weighted share of net worth <= 0 within alpha-quintile q
%   Elog/Vlog    weighted mean/variance of log|net worth| on each side
%   CORR         weighted correlation of log|net worth| with alphahat
% where alphahat_i is the person-level mean of the first-stage residual
% log wage (the empirical counterpart of Kaplan's alpha_i), and net worth
% is normalized by the weighted average ANNUALIZED wage (hourly wage x
% the 5200-hour time endowment) of the full working-age sample -- the
% unit Kaplan uses for wealth-like quantities (Table 1 note) and the one
% consistent with the model's mean(exp(kappa_j)) scale. 7 of the 9
% parameters are scale-free; only the two Elog values depend on the
% normalization convention.
%
% Inputs
%   PSIDpanel  restricted-sample panel struct (needs hhidentifier,
%              age_head, year, potentialworkexp, real_wealth,
%              real_income, weight)
%   resWage    residuals from the first-stage log-wage regression,
%              aligned with the PSIDpanel rows (NaN outside the
%              regression sample)
%   opts       optional struct:
%                .expRangeInit  experience cells for the fit (default 3:5)
%                .nAlphaBins    alpha quantile bins (default 5, matching
%                               the model's n_alpha gridpoints)
%                .verbose       default 1 (prints a comparison against
%                               Kaplan's published Fortran values)
%
% Output: InitialWealthParams struct with fields
%   Pk0zero (1 x nAlphaBins), Elogk0pos, Vlogk0pos, CORRlogk0apos,
%   Elogk0neg, Vlogk0neg, CORRlogk0aneg,
%   avgEarnings (the normalization, real base-year dollars),
%   diagnostics (sample counts, quintile cutoffs)
%
% Person-key caveat: alphahat uses the approximate person key
% hhidentifier x birth-year (same spirit as the autocovariance step's
% approximate tracking); the fully rigorous ER30001+ER30002 merge is the
% documented follow-up there and would refine alphahat here too.

if nargin<3 || isempty(opts), opts = struct(); end
if ~isfield(opts,'expRangeInit'), opts.expRangeInit = 3:5; end
if ~isfield(opts,'nAlphaBins'),   opts.nAlphaBins   = 5;   end
if ~isfield(opts,'verbose'),      opts.verbose      = 1;   end

%% alphahat: person-level mean residual log wage -------------------------
pkey  = PSIDpanel.hhidentifier*1e4 + (PSIDpanel.year - PSIDpanel.age_head);
valid = ~isnan(resWage) & ~isnan(pkey);
[personIds, ~, gidx] = unique(pkey(valid));
alphahat_person = accumarray(gidx, resWage(valid)) ./ accumarray(gidx, 1);

%% Normalization: average ANNUALIZED wage, full working-age sample -------
% Kaplan expresses wealth-like quantities in multiples of the "average
% annualized hourly wage" (Table 1 note): hourly wage x the 5200-hour
% time endowment. This is also the model-consistent unit: the model's
% average wage at full time endowment (H=1) is mean(exp(kappa_j)).
% [Empirical check: with this convention our fitted Elog values line up
% with Kaplan's Fortran values almost exactly; with an average-EARNINGS
% normalization both Elog values sit ~0.76 log points higher, i.e. a pure
% units shift of the ~5200/2100 endowment-to-hours ratio.]
Hendow = 5200;
wMask0 = ~isnan(PSIDpanel.real_hourlywage) & PSIDpanel.weight > 0 ...
       & ismember(PSIDpanel.potentialworkexp, 3:38);
avgAnnualizedWage = Hendow * sum(PSIDpanel.weight(wMask0).*PSIDpanel.real_hourlywage(wMask0)) ...
                  / sum(PSIDpanel.weight(wMask0));
% average annual earnings kept as a diagnostic (and for unit conversions)
eMask = ~isnan(PSIDpanel.real_income) & PSIDpanel.weight > 0 ...
      & ismember(PSIDpanel.potentialworkexp, 3:38);
avgEarnings = sum(PSIDpanel.weight(eMask).*PSIDpanel.real_income(eMask)) ...
            / sum(PSIDpanel.weight(eMask));

%% Young-household wealth sample ----------------------------------------
wMask = ismember(PSIDpanel.potentialworkexp, opts.expRangeInit) ...
      & ~isnan(PSIDpanel.real_wealth) & PSIDpanel.weight > 0 & ~isnan(pkey);
[hasA, locA] = ismember(pkey(wMask), personIds);

w   = PSIDpanel.real_wealth(wMask) / avgAnnualizedWage;   % net worth, model units
wt  = PSIDpanel.weight(wMask);
ah  = nan(size(w));
ah(hasA) = alphahat_person(locA(hasA));

% rows without an alphahat (person never in the wage-regression sample)
% cannot be quintile-assigned; drop them from the fit
nNoAlpha = nnz(~hasA);
w  = w(~isnan(ah)); wt = wt(~isnan(ah)); ah = ah(~isnan(ah));
nFit = numel(w);

%% Pk0zero by alphahat quantile bin -------------------------------------
nB = opts.nAlphaBins;
[ahSorted, sIdx] = sort(ah);
cumwt = cumsum(wt(sIdx)) / sum(wt);
cutIdx = zeros(1, nB-1);
for qq = 1:nB-1
    cutIdx(qq) = find(cumwt >= qq/nB, 1);
end
cutoffs = ahSorted(cutIdx)';
bin = ones(size(ah));
for qq = 1:nB-1
    bin(ah > cutoffs(qq)) = qq + 1;
end

Pk0zero = nan(1, nB);
for qq = 1:nB
    m = (bin == qq);
    Pk0zero(qq) = sum(wt(m & w <= 0)) / sum(wt(m));
end

%% Lognormal branches with alphahat correlation -------------------------
% Positive side
mp  = (w > 0);
lw  = log(w(mp));  wp = wt(mp);  ap = ah(mp);
mE  = sum(wp.*lw)/sum(wp);
Elogk0pos = mE;
Vlogk0pos = sum(wp.*(lw - mE).^2)/sum(wp);
mA  = sum(wp.*ap)/sum(wp);
vA  = sum(wp.*(ap - mA).^2)/sum(wp);
CORRlogk0apos = (sum(wp.*(lw - mE).*(ap - mA))/sum(wp)) / sqrt(Vlogk0pos*vA);

% Negative side (strictly negative; exact zeros belong to the mass point)
mn  = (w < 0);
lwn = log(-w(mn));  wn = wt(mn);  an = ah(mn);
mEn = sum(wn.*lwn)/sum(wn);
Elogk0neg = mEn;
Vlogk0neg = sum(wn.*(lwn - mEn).^2)/sum(wn);
mAn = sum(wn.*an)/sum(wn);
vAn = sum(wn.*(an - mAn).^2)/sum(wn);
CORRlogk0aneg = (sum(wn.*(lwn - mEn).*(an - mAn))/sum(wn)) / sqrt(Vlogk0neg*vAn);

%% Assemble --------------------------------------------------------------
InitialWealthParams = struct();
InitialWealthParams.Pk0zero       = Pk0zero;
InitialWealthParams.Elogk0pos     = Elogk0pos;
InitialWealthParams.Vlogk0pos     = Vlogk0pos;
InitialWealthParams.CORRlogk0apos = CORRlogk0apos;
InitialWealthParams.Elogk0neg     = Elogk0neg;
InitialWealthParams.Vlogk0neg     = Vlogk0neg;
InitialWealthParams.CORRlogk0aneg = CORRlogk0aneg;
InitialWealthParams.avgAnnualizedWage = avgAnnualizedWage;
InitialWealthParams.avgEarnings   = avgEarnings;
InitialWealthParams.diagnostics = struct('nFit', nFit, 'nPos', nnz(mp), ...
    'nNeg', nnz(mn), 'nZero', nnz(w==0), 'nNoAlpha', nNoAlpha, ...
    'alphahatQuintileCutoffs', cutoffs, 'expRangeInit', opts.expRangeInit);

if opts.verbose
    fprintf('Initial wealth distribution fit (PSID, exper %d-%d): %d obs (%d pos, %d neg, %d zero; %d dropped for missing alphahat)\n', ...
        opts.expRangeInit(1), opts.expRangeInit(end), nFit, nnz(mp), nnz(mn), nnz(w==0), nNoAlpha);
    fprintf('  wealth normalized by avg annualized wage (hourly wage x 5200) = %.0f; avg annual earnings = %.0f (base-year dollars)\n', ...
        avgAnnualizedWage, avgEarnings);
    fprintf('  %-14s  %-28s  %s\n', 'param', 'ours', 'Kaplan (SetParameters.f90)');
    fprintf('  %-14s  [%s]  [0.32 0.28 0.25 0.15 0.16]\n', 'Pk0zero', sprintf('%.2f ', Pk0zero));
    fprintf('  %-14s  %-28.2f  -2.4\n', 'Elogk0pos', Elogk0pos);
    fprintf('  %-14s  %-28.2f  2.4\n',  'Vlogk0pos', Vlogk0pos);
    fprintf('  %-14s  %-28.2f  0.10\n', 'CORRlogk0apos', CORRlogk0apos);
    fprintf('  %-14s  %-28.2f  -2.9\n', 'Elogk0neg', Elogk0neg);
    fprintf('  %-14s  %-28.2f  2.1\n',  'Vlogk0neg', Vlogk0neg);
    fprintf('  %-14s  %-28.2f  0.17\n', 'CORRlogk0aneg', CORRlogk0aneg);
    fprintf('  (Elog values depend on the earnings normalization; the other 7 parameters are scale-free)\n');
end

end
