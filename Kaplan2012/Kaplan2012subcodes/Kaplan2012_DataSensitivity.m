% Kaplan2012_DataSensitivity
%
% Kaplan (2012) Appendix C: sensitivity of the life-cycle profiles to the empirical choices (his Figures 11,
% 12, 13 and 15). For each variant computes, by life-cycle cell 3-38, the nine profiles he plots:
%   mean log wage, mean log hours (PSID), mean log consumption (CEX, normalized to 0 at the first cell),
%   variance of residual log wage, log hours (PSID), log consumption (CEX),
%   covariance of residual log wage and log hours (PSID), of log hours and log consumption, and of log wage
%   and log consumption (CEX, the head's hours and wage).
% First stage as in the main text: Kaplan2012_PSIDResidualRegression (life-cycle dummies, education x year
% dummies, race), unweighted, residual second moments within each cell.
% Variants:
%   Figure 11: single-earner sample (baseline), two-earner households, full sample
%   Figure 12: potential experience (baseline) against age as the life-cycle variable, age 22-57 plotted
%              against age-19 so both run 3-38 (same sample)
%   Figure 13 (his Appendix C.3): second moments averaged with time effects (each year weighted equally
%              within a cell: weights 1/N(t,y)), cohort effects (education x cohort dummies in the first stage,
%              each cohort weighted equally within a cell: weights 1/N(t,k), cohort k=year-t), and raw (plain
%              averages, the baseline); mean profiles from the year-dummy and cohort-dummy regressions, and
%              for raw the plain average of the log variable in each cell
%   Figure 14: CEX consumption under three definitions (nondurables, plus services from durables, total
%              expenditure; Appendix C.4), common CU-years 1984-2003
%   Figure 15: CEX consumption per equivalent adult under five equivalence scales, and per household (raw)
%
% Reads  ./Data/PSIDdata_restrictedsample.mat (PSIDpanel, PSIDpanel_allearners), ./Data/CEXpanel.mat,
%        ./Data/CEXpanel_allearners.mat, ./Data/CEXcpi.mat
% Writes ./SavedOutput/Kaplan2012_DataSensitivity.mat

load ./Data/PSIDdata_restrictedsample.mat PSIDpanel PSIDpanel_allearners
load ./Data/CEXpanel.mat CEXpanel
load ./Data/CEXpanel_allearners.mat CEXpanel_allearners
load ./Data/CEXcpi.mat cpiTable  % CPI-U, base 2000, saved by Kaplan2012_EmpiricalMoments_CEX

expRange_ds = 3:38;
nT_ds = numel(expRange_ds);
regOpts_ds = struct('verbose',0,'expRange',expRange_ds);
regOptsNoLog_ds = struct('verbose',0,'expRange',expRange_ds,'logTransform',false);
statNames_ds = {'meanlogwage','meanloghours','meanlogcons','varlogwage','varloghours','varlogcons', ...
                'covwagehours','covhourscons','covwagecons'};

% PSID samples as structs of column vectors (unweighted: weight = valid indicator, as in the main text)
psidFields_ds = {'real_hourlywage','hoursworked','potentialworkexp','year','educbucket','iswhite','weight','age_head'};
psidSingle_ds = struct(); psidFull_ds = struct(); psidMarried_ds = struct();
twoEarner_ds = ~PSIDpanel_allearners.singleearner(:);
for ff=1:numel(psidFields_ds)
    psidSingle_ds.(psidFields_ds{ff}) = PSIDpanel.(psidFields_ds{ff})(:);
    psidFull_ds.(psidFields_ds{ff}) = PSIDpanel_allearners.(psidFields_ds{ff})(:);
    psidMarried_ds.(psidFields_ds{ff}) = psidFull_ds.(psidFields_ds{ff})(twoEarner_ds);
end
% CEX samples: male heads, the columns the first stage needs
cexTabs_ds = {CEXpanel, CEXpanel_allearners, CEXpanel_allearners};
cexKeep_ds = {CEXpanel.sex_head==1, CEXpanel_allearners.sex_head==1, ...
              CEXpanel_allearners.sex_head==1 & (CEXpanel_allearners.earn_secondmax >= 0.5*CEXpanel_allearners.earn_head)};

% Variants: name, PSID sample (1 single, 2 full, 3 two-earner), CEX sample (same coding), life-cycle variable
% (1 experience, 2 age-19), first-stage time control (1 year, 2 cohort), second-moment weights (1 raw, 2 time
% effects, 3 cohort effects), means (1 regression, 2 plain cell averages)
variants_ds = {'single',1,1,1,1,1,1; 'twoearner',3,3,1,1,1,1; 'full',2,2,1,1,1,1; 'age',1,1,2,1,1,1; ...
               'timeeffects',1,1,1,1,2,1; 'cohorteffects',1,1,1,2,3,1; 'raw',1,1,1,1,1,2};
psidSamples_ds = {psidSingle_ds, psidFull_ds, psidMarried_ds};
DataSensitivity = struct();
DataSensitivity.expRange = expRange_ds;
for vv=1:size(variants_ds,1)
    out_ds = struct();
    % --- PSID: wage and hours ---
    P = psidSamples_ds{variants_ds{vv,2}};
    P.weight = double(P.weight > 0);
    if variants_ds{vv,4}==2
        P.potentialworkexp = P.age_head - 19;       % age 22-57 -> 3-38
    end
    lc_ds = P.potentialworkexp;
    if variants_ds{vv,5}==2
        P.year = P.year - P.potentialworkexp;       % cohort k = year - t replaces year in the education x time dummies
    end
    [mW, rW] = Kaplan2012_PSIDResidualRegression(P, 'real_hourlywage', regOpts_ds);
    [mH, rH] = Kaplan2012_PSIDResidualRegression(P, 'hoursworked', regOpts_ds);
    timeVar_ds = P.year;   % year, or cohort in the cohort variant
    if variants_ds{vv,6}==2
        timeVar_ds = psidSamples_ds{variants_ds{vv,2}}.year(:);
    end
    pairs_ds = {rW, rW; rH, rH; rW, rH};          % (wage,wage), (hours,hours), (wage,hours)
    pairOut_ds = {'varlogwage','varloghours','covwagehours'};
    for pp=1:3
        v_ds = nan(1,nT_ds);
        for kk=1:nT_ds
            m_ds = (lc_ds==expRange_ds(kk)) & ~isnan(pairs_ds{pp,1}) & ~isnan(pairs_ds{pp,2}) & P.weight>0;
            if nnz(m_ds) < 20, continue, end
            r1 = pairs_ds{pp,1}(m_ds); r2 = pairs_ds{pp,2}(m_ds);
            if variants_ds{vv,6}==1
                w_ds = ones(nnz(m_ds),1);
            else % equal weight for each year (time effects) or cohort (cohort effects) within the cell
                [~,~,g_ds] = unique(timeVar_ds(m_ds));
                w_ds = 1 ./ accumarray(g_ds, 1);
                w_ds = w_ds(g_ds);
            end
            mu1 = sum(w_ds.*r1)/sum(w_ds); mu2 = sum(w_ds.*r2)/sum(w_ds);
            v_ds(kk) = sum(w_ds.*(r1-mu1).*(r2-mu2))/sum(w_ds);
        end
        out_ds.(pairOut_ds{pp}) = v_ds;
    end
    if variants_ds{vv,7}==1
        out_ds.meanlogwage = mW; out_ds.meanloghours = mH;
    else % plain average of the log variable in each cell
        out_ds.meanlogwage = nan(1,nT_ds); out_ds.meanloghours = nan(1,nT_ds);
        for kk=1:nT_ds
            m_ds = (lc_ds==expRange_ds(kk)) & P.real_hourlywage>0 & P.hoursworked>0 & P.weight>0;
            out_ds.meanlogwage(kk) = mean(log(P.real_hourlywage(m_ds)));
            out_ds.meanloghours(kk) = mean(log(P.hoursworked(m_ds)));
        end
    end
    % --- CEX: consumption, and its covariances with the head's hours and wage ---
    Ctab = cexTabs_ds{variants_ds{vv,3}};
    ck = cexKeep_ds{variants_ds{vv,3}};
    C = struct();
    % CEX consumption and earnings are nominal; deflate them, since the cohort-effects and raw profiles do not
    % absorb inflation the way the year dummies do (for the year-effects profiles this changes nothing)
    [~, cpiIdx_ds] = ismember(Ctab.year(ck), cpiTable(:,1));
    logcpi_ds = log(cpiTable(cpiIdx_ds,2));
    C.log_ndurable_pe = Ctab.log_ndurable_pe(ck) - logcpi_ds;
    C.potentialworkexp = Ctab.potexp(ck);
    C.year = Ctab.year(ck);
    C.weight = double(Ctab.weight(ck) > 0);
    C.educbucket = Ctab.educbucket(ck);
    C.iswhite = double(Ctab.race_head(ck)==1); C.iswhite(isnan(Ctab.race_head(ck))) = NaN;
    C.loghours = log(Ctab.annualhours_head(ck));
    wageC_ds = Ctab.earn_head(ck) ./ Ctab.annualhours_head(ck); wageC_ds(wageC_ds<=0) = NaN;
    C.logwage = log(wageC_ds) - logcpi_ds;
    if variants_ds{vv,4}==2
        C.potentialworkexp = Ctab.age_head(ck) - 19;
    end
    lcC_ds = C.potentialworkexp;
    yearC_ds = C.year;
    if variants_ds{vv,5}==2
        C.year = C.year - C.potentialworkexp;
    end
    [mC, rC] = Kaplan2012_PSIDResidualRegression(C, 'log_ndurable_pe', regOptsNoLog_ds);
    [~, rHc] = Kaplan2012_PSIDResidualRegression(C, 'loghours', regOptsNoLog_ds);
    [~, rWc] = Kaplan2012_PSIDResidualRegression(C, 'logwage', regOptsNoLog_ds);
    timeVarC_ds = C.year;
    if variants_ds{vv,6}==2
        timeVarC_ds = yearC_ds;
    end
    pairsC_ds = {rC, rC; rHc, rC; rWc, rC};
    pairOutC_ds = {'varlogcons','covhourscons','covwagecons'};
    for pp=1:3
        v_ds = nan(1,nT_ds);
        for kk=1:nT_ds
            m_ds = (lcC_ds==expRange_ds(kk)) & ~isnan(pairsC_ds{pp,1}) & ~isnan(pairsC_ds{pp,2}) & C.weight>0;
            if nnz(m_ds) < 20, continue, end
            r1 = pairsC_ds{pp,1}(m_ds); r2 = pairsC_ds{pp,2}(m_ds);
            if variants_ds{vv,6}==1
                w_ds = ones(nnz(m_ds),1);
            else
                [~,~,g_ds] = unique(timeVarC_ds(m_ds));
                w_ds = 1 ./ accumarray(g_ds, 1);
                w_ds = w_ds(g_ds);
            end
            mu1 = sum(w_ds.*r1)/sum(w_ds); mu2 = sum(w_ds.*r2)/sum(w_ds);
            v_ds(kk) = sum(w_ds.*(r1-mu1).*(r2-mu2))/sum(w_ds);
        end
        out_ds.(pairOutC_ds{pp}) = v_ds;
    end
    if variants_ds{vv,7}==1
        out_ds.meanlogcons = mC - mC(1);
    else
        out_ds.meanlogcons = nan(1,nT_ds);
        for kk=1:nT_ds
            out_ds.meanlogcons(kk) = mean(C.log_ndurable_pe(lcC_ds==expRange_ds(kk) & ~isnan(C.log_ndurable_pe)));
        end
        out_ds.meanlogcons = out_ds.meanlogcons - out_ds.meanlogcons(1);
    end
    DataSensitivity.(variants_ds{vv,1}) = out_ds;
end

% --- Figure 15: equivalence scales (CEX, baseline sample) ---
ck = CEXpanel.sex_head==1;
adults_ds = CEXpanel.fam_size(ck) - CEXpanel.nlt18(ck);
kids_ds = CEXpanel.nlt18(ck);
scaleNames_ds = {'Raw','DeatonPaxson','SlesnickUlker','OECD','OECDmodified','SquareRoot'};
scales_ds = {ones(size(adults_ds)), adults_ds + 0.5*kids_ds, sqrt(adults_ds + 0.5*kids_ds), 1 + 0.7*(adults_ds-1) + 0.5*kids_ds, ...
             1 + 0.5*(adults_ds-1) + 0.3*kids_ds, sqrt(CEXpanel.fam_size(ck))};
fprintf('Kaplan2012_DataSensitivity: OECD-modified scale here vs the panel''s: max abs diff %.2g (should be 0)\n', ...
        max(abs(scales_ds{5} - CEXpanel.oecd_scale(ck))))
C = struct();
C.potentialworkexp = CEXpanel.potexp(ck);
C.year = CEXpanel.year(ck);
C.weight = double(CEXpanel.weight(ck) > 0);
C.educbucket = CEXpanel.educbucket(ck);
C.iswhite = double(CEXpanel.race_head(ck)==1); C.iswhite(isnan(CEXpanel.race_head(ck))) = NaN;
for ss=1:numel(scaleNames_ds)
    nd_ds = CEXpanel.nondurable(ck);
    nd_ds(nd_ds<=0) = NaN; % the first stage is told not to log, so it does not screen out -Inf
    C.logc = log(nd_ds ./ scales_ds{ss});
    [mC, rC] = Kaplan2012_PSIDResidualRegression(C, 'logc', regOptsNoLog_ds);
    v_ds = nan(1,nT_ds);
    for kk=1:nT_ds
        m_ds = (C.potentialworkexp==expRange_ds(kk)) & ~isnan(rC);
        if nnz(m_ds) < 20, continue, end
        r1 = rC(m_ds);
        v_ds(kk) = mean((r1-mean(r1)).^2);
    end
    DataSensitivity.equivscale.(scaleNames_ds{ss}).meanlogcons = mC - mC(1);
    DataSensitivity.equivscale.(scaleNames_ds{ss}).varlogcons = v_ds;
end

% --- Figure 14: consumption definitions (CEX, baseline sample, OECD-modified scale) ---
% Nondurables (the main text), nondurables plus services from durables, and total expenditure (Kaplan
% Appendix C.4; built in Kaplan2012_CEXConsumptionPanel). All three on the same CU-years: those with all
% three positive, which leaves out survey years 1980-81 (no owner rental equivalence in those files), so
% the differences between the lines come from the definition alone. Same first stage and C struct as Figure 15.
consDefNames_ds = {'Nondurables','NondurServices','TotalExpenditure'};
consDefs_ds = {CEXpanel.nondurable(ck), CEXpanel.nondurservices(ck), CEXpanel.totalexpenditure(ck)};
commonC_ds = consDefs_ds{1}>0 & consDefs_ds{2}>0 & consDefs_ds{3}>0;
fprintf('Kaplan2012_DataSensitivity: Figure 14 common sample %d of %d male-head CU-years (survey years %d-%d)\n', ...
        nnz(commonC_ds), numel(commonC_ds), min(C.year(commonC_ds)), max(C.year(commonC_ds)))
for ss=1:numel(consDefNames_ds)
    cd_ds = consDefs_ds{ss};
    cd_ds(~commonC_ds) = NaN; % the first stage is told not to log, so it does not screen out -Inf
    C.logc = log(cd_ds ./ CEXpanel.oecd_scale(ck));
    [mC, rC] = Kaplan2012_PSIDResidualRegression(C, 'logc', regOptsNoLog_ds);
    v_ds = nan(1,nT_ds);
    for kk=1:nT_ds
        m_ds = (C.potentialworkexp==expRange_ds(kk)) & ~isnan(rC);
        if nnz(m_ds) < 20, continue, end
        r1 = rC(m_ds);
        v_ds(kk) = mean((r1-mean(r1)).^2);
    end
    DataSensitivity.consdef.(consDefNames_ds{ss}).meanlogcons = mC - mC(1);
    DataSensitivity.consdef.(consDefNames_ds{ss}).varlogcons = v_ds;
end
DataSensitivity.consDefNames = consDefNames_ds;
DataSensitivity.statNames = statNames_ds;
DataSensitivity.scaleNames = scaleNames_ds;
save ./SavedOutput/Kaplan2012_DataSensitivity.mat DataSensitivity
fprintf('Kaplan2012_DataSensitivity: wrote SavedOutput/Kaplan2012_DataSensitivity.mat (%d variants + %d equivalence scales)\n', ...
        size(variants_ds,1), numel(scaleNames_ds))
