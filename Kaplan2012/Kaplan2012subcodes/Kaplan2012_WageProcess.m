% Kaplan2012_WageProcess
%
% Kaplan (2012) Appendix E: estimation of the wage process (his Table 4 and Figure 16). On the residual log
% wage omega_it of the first-stage regression (PSID, the main sample),
%   omega_it = alpha_i + z_it + eps_it,  z_it = rho z_it-1 + eta_it,  z_i0 = 0,
% with V(alpha)=va, V(eta)=veta, V(eps)=veps. The autocovariance of omega between experience t and t+j is
%   va + rho^j V(z_t) + 1{j=0} V(eps_t),   V(z_t) = sum_{s=0}^{t-1} rho^(2s) V(eta at t-s)
% (his E.1). Moments: the autocovariances in each experience/year cell (t, j, y), y the year of the first
% observation, lags j=0..25 years, cells with at least 30 pairs (his E.2); a person's observations are linked
% by PSIDpanel.personid. GMM with each cell weighted by its number of pairs n (moment standard errors
% proportional to n^(-1/2)).
% Four specifications, as in his Table 4:
%   (1) year effects in the first stage, transitory variance a quartic in experience, veta constant
%   (2) the same with cohort effects in the first stage (education x cohort dummies, cohort = year - t)
%   (3)-(4) as (1)-(2) but with time effects in the shock variances instead of the experience quartic: veta
%       and veps quartics in calendar year (smooth year effects; years before the sample take the first
%       sample year's value)
% Reported veps (and veta in 3-4) are averages over the cells' experience levels or survey years. 90%
% confidence intervals from 250 bootstrap draws resampling persons (the first stage is not re-estimated).
%
% Reads  ./Data/PSIDdata_restrictedsample.mat (PSIDpanel)
% Writes ./SavedOutput/Kaplan2012_WageProcess.mat

load ./Data/PSIDdata_restrictedsample.mat PSIDpanel
expRange_wp = 3:38;
maxLag_wp = 25;
minN_wp = 30;
Bwp = 250;
wpRegOpts = struct('verbose',0,'expRange',expRange_wp);

P = struct();
wpFields = {'real_hourlywage','potentialworkexp','year','educbucket','iswhite','weight','personid'};
for ff=1:numel(wpFields)
    P.(wpFields{ff}) = PSIDpanel.(wpFields{ff})(:);
end
P.weight = double(P.weight > 0);
[~, resYear_wp] = Kaplan2012_PSIDResidualRegression(P, 'real_hourlywage', wpRegOpts);
Pc = P;
Pc.year = P.year - P.potentialworkexp;   % cohort replaces year in the education x time dummies
[~, resCohort_wp] = Kaplan2012_PSIDResidualRegression(Pc, 'real_hourlywage', wpRegOpts);

% All pairs of a person's observations up to maxLag years apart (each pair once, j>=0)
ok_wp = ~isnan(resYear_wp) & ~isnan(resCohort_wp);
idx_wp = find(ok_wp);
[~, ordp] = sortrows([P.personid(idx_wp), P.year(idx_wp)]);
idx_wp = idx_wp(ordp);
pid_wp = P.personid(idx_wp);
grpStart_wp = [true; pid_wp(2:end)~=pid_wp(1:end-1)];
grpId_wp = cumsum(grpStart_wp);
firstIdx_wp = find(grpStart_wp);
lastIdx_wp = [firstIdx_wp(2:end)-1; numel(idx_wp)];
pairA = cell(numel(firstIdx_wp),1); pairB = cell(numel(firstIdx_wp),1);
for gg=1:numel(firstIdx_wp)
    rows_g = idx_wp(firstIdx_wp(gg):lastIdx_wp(gg));
    [ia, ib] = ndgrid(1:numel(rows_g), 1:numel(rows_g));
    keepPair = ib(:) >= ia(:);
    a = rows_g(ia(keepPair)); b = rows_g(ib(keepPair));
    lagOK = (P.year(b) - P.year(a)) <= maxLag_wp;
    pairA{gg} = a(lagOK); pairB{gg} = b(lagOK);
end
pairPerson_wp = repelem((1:numel(firstIdx_wp))', cellfun(@numel,pairA));
pairA = vertcat(pairA{:}); pairB = vertcat(pairB{:});
pairT_wp = P.potentialworkexp(pairA);
pairJ_wp = P.year(pairB) - P.year(pairA);
pairY_wp = P.year(pairA);
inRange_wp = ismember(pairT_wp, expRange_wp) & (pairT_wp + pairJ_wp) <= expRange_wp(end);
pairA = pairA(inRange_wp); pairB = pairB(inRange_wp); pairPerson_wp = pairPerson_wp(inRange_wp);
pairT_wp = pairT_wp(inRange_wp); pairJ_wp = pairJ_wp(inRange_wp); pairY_wp = pairY_wp(inRange_wp);
[cellKey_wp, ~, pairCell_wp] = unique([pairT_wp, pairJ_wp, pairY_wp], 'rows');
nCell_wp = size(cellKey_wp,1);
fprintf('Kaplan2012_WageProcess: %d persons, %d pairs in %d experience/lag/year cells\n', numel(firstIdx_wp), numel(pairA), nCell_wp);

% Specifications: first-stage residuals (1 year, 2 cohort) and variance structure (1 experience quartic, 2 time)
specs_wp = [1 1; 2 1; 1 2; 2 2];
resAll_wp = {resYear_wp, resCohort_wp};
tc_wp = cellKey_wp(:,1); jc_wp = cellKey_wp(:,2); yc_wp = cellKey_wp(:,3);
xT_wp = (tc_wp - 20)/10;                       % rescaled experience for the quartic
xY_wp = (yc_wp - 1985)/10;                     % rescaled calendar year for the time-effects quartics
% For the time effects: the persistent shock of each earlier year s=0..t-1 back from the cell's first year
sBack_wp = repmat(0:expRange_wp(end)-1, nCell_wp, 1);
maskBack_wp = sBack_wp < tc_wp;
xYback_wp = (max(yc_wp - sBack_wp, min(yc_wp)) - 1985)/10;  % years before the first survey year take its value
rngState_wp = rng;   % restored at the end, so the driver's later random draws are unaffected
rng(20120810, 'twister');
lsqOpts_wp = optimoptions('lsqnonlin','Display','off','MaxFunctionEvaluations',20000,'MaxIterations',2000);
WageProcess = struct();
WageProcess.expRange = expRange_wp;
for ss=1:4
    resid_wp = resAll_wp{specs_wp(ss,1)};
    prodPair = resid_wp(pairA) .* resid_wp(pairB);
    if specs_wp(ss,2)==1
        % theta = [rho, va, veta, c0..c4]: veps_t = c0 + c1 x + ... + c4 x^4, x = (t-20)/10
        modelFn = @(th,U) th(2) + th(1).^jc_wp(U) .* th(3) .* (1 - th(1).^(2*tc_wp(U))) ./ (1 - th(1)^2) ...
            + (jc_wp(U)==0) .* (th(4) + th(5)*xT_wp(U) + th(6)*xT_wp(U).^2 + th(7)*xT_wp(U).^3 + th(8)*xT_wp(U).^4);
        th0 = [0.95, 0.06, 0.02, 0.08, 0, 0, 0, 0];
        lb = [0.5, 0, 0, -1, -1, -1, -1, -1]; ub = [0.9999, 1, 1, 1, 1, 1, 1, 1];
    else
        % theta = [rho, va, a0..a4, b0..b4]: veta(y) = a0 + a1 x + ... + a4 x^4 and veps(y) likewise with b, x=(y-1985)/10
        modelFn = @(th,U) th(2) + th(1).^jc_wp(U) .* sum(maskBack_wp(U,:) .* th(1).^(2*sBack_wp(U,:)) .* ...
            (th(3) + th(4)*xYback_wp(U,:) + th(5)*xYback_wp(U,:).^2 + th(6)*xYback_wp(U,:).^3 + th(7)*xYback_wp(U,:).^4), 2) ...
            + (jc_wp(U)==0) .* (th(8) + th(9)*xY_wp(U) + th(10)*xY_wp(U).^2 + th(11)*xY_wp(U).^3 + th(12)*xY_wp(U).^4);
        th0 = [0.95, 0.06, 0.02, 0, 0, 0, 0, 0.08, 0, 0, 0, 0];
        lb = [0.5, 0, -1, -1, -1, -1, -1, -1, -1, -1, -1, -1]; ub = [0.9999, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1];
    end
    bootSumm = nan(Bwp,4);
    for bb=0:Bwp
        if bb==0
            wPair = ones(numel(prodPair),1);
        else % resample persons: each pair weighted by its person's number of draws
            drawCount = accumarray(randi(numel(firstIdx_wp), numel(firstIdx_wp), 1), 1, [numel(firstIdx_wp),1]);
            wPair = drawCount(pairPerson_wp);
        end
        nC = accumarray(pairCell_wp, wPair, [nCell_wp,1]);
        mC = accumarray(pairCell_wp, wPair.*prodPair, [nCell_wp,1]) ./ nC;
        useC = find(nC >= minN_wp);
        resFn = @(th) sqrt(nC(useC)) .* (mC(useC) - modelFn(th,useC));
        if bb>0, th0 = thHat; end
        th = lsqnonlin(resFn, th0, lb, ub, lsqOpts_wp);
        if specs_wp(ss,2)==1
            xE = (expRange_wp-20)/10;
            vepsT = th(4) + th(5)*xE + th(6)*xE.^2 + th(7)*xE.^3 + th(8)*xE.^4;
            summ = [th(1), th(2), th(3), mean(vepsT)];
        else
            xS = (unique(yc_wp)'-1985)/10;
            summ = [th(1), th(2), mean(th(3)+th(4)*xS+th(5)*xS.^2+th(6)*xS.^3+th(7)*xS.^4), ...
                    mean(th(8)+th(9)*xS+th(10)*xS.^2+th(11)*xS.^3+th(12)*xS.^4)];
        end
        if bb==0
            thHat = th; summHat = summ;
            fitHat = modelFn(th,(1:nCell_wp)');
            if specs_wp(ss,2)==1, vepsHat = vepsT; end
            mHat = mC; nHat = nC; useHat = false(nCell_wp,1); useHat(useC) = true;
        else
            bootSumm(bb,:) = summ;
        end
    end
    % 90% interval: 5th and 95th percentiles of the bootstrap draws (order statistics, no Statistics Toolbox)
    bootSorted = sort(bootSumm,1);
    ci90 = [bootSorted(max(1,round(0.05*Bwp)),:); bootSorted(round(0.95*Bwp),:)];
    sp = sprintf('spec%i',ss);
    WageProcess.(sp).estimates = summHat;             % [rho, va, veta, veps]
    WageProcess.(sp).ci90 = ci90;
    WageProcess.(sp).theta = thHat;
    if specs_wp(ss,2)==1
        WageProcess.(sp).vepsByExp = vepsHat;
        % Figure 16 inputs, pooled over years: variance by experience and average autocovariance by lag, data
        % and model; and the variance decomposition
        varData = nan(1,numel(expRange_wp)); varModel = nan(1,numel(expRange_wp));
        for kk=1:numel(expRange_wp)
            c0 = useHat & tc_wp==expRange_wp(kk) & jc_wp==0;
            varData(kk) = sum(nHat(c0).*mHat(c0))/sum(nHat(c0));
            varModel(kk) = sum(nHat(c0).*fitHat(c0))/sum(nHat(c0));
        end
        acData = nan(1,maxLag_wp+1); acModel = nan(1,maxLag_wp+1);
        for jj=0:maxLag_wp
            cj = useHat & jc_wp==jj;
            if any(cj)
                acData(jj+1) = sum(nHat(cj).*mHat(cj))/sum(nHat(cj));
                acModel(jj+1) = sum(nHat(cj).*fitHat(cj))/sum(nHat(cj));
            end
        end
        WageProcess.(sp).varData = varData; WageProcess.(sp).varModel = varModel;
        WageProcess.(sp).acData = acData; WageProcess.(sp).acModel = acModel;
        WageProcess.(sp).decompAlpha = thHat(2)*ones(1,numel(expRange_wp));
        WageProcess.(sp).decompPersistent = thHat(3)*(1-thHat(1).^(2*expRange_wp))/(1-thHat(1)^2);
        WageProcess.(sp).decompTransitory = vepsHat;
    end
    fprintf('Kaplan2012_WageProcess spec %i: rho %.3f, va %.3f, veta %.3f, veps %.3f (%d cells used)\n', ss, summHat, nnz(useHat));
end
WageProcess.lags = 0:maxLag_wp;
save ./SavedOutput/Kaplan2012_WageProcess.mat WageProcess
rng(rngState_wp);
