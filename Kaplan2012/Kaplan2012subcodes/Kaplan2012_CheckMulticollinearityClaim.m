% Kaplan2012_CheckMulticollinearityClaim
%
% Tests the identification claim behind Kaplan's NESTED calibration of
% beta and E[phi] (rtsecBetaKY / rtsecAggHours inside every outer SMM
% objective evaluation): namely that
%   (i)  the outer GMM target moments (life-cycle mean profiles of
%        consumption and hours) respond to beta and to E[phi] in nearly
%        COLLINEAR directions, so the two are hard to distinguish from
%        those moments alone; while
%   (ii) the two calibration targets -- the 75th percentile of assets at
%        the last working age (beta's target, Kaplan's targetP75K) and
%        aggregate hours (E[phi]'s target, his targethours=0.44) -- form
%        a strongly DIAGONAL 2x2 system in (beta, E[phi]), so 1-D
%        root-finds pin them cleanly.
%
% Method: solve the model on two one-dimensional grids, one over beta
% and one over a proportional scaling s of the phi distribution (scaling
% E[phi] while holding its CV fixed -- the CV is an outer estimated
% parameter). At each grid point compute:
%   - the means-only GMM moment vector (Kaplan's first-moments target
%     set: log consumption profile slope normalized at the first cell,
%     35 moments + log hours profile, 36 moments), using log(Mean) as
%     the stand-in for the mean-of-log profiles (exact Elog model stats
%     arrive with the estimation's CustomModelStats; the Jensen gap is
%     near-constant across ages so slopes/directions are barely affected);
%   - the wealth calibration target: p75 of assets at age Jr-1, in
%     average-annualized-wage units (comparable to Kaplan's 3.52);
%   - aggregate hours: age-weighted mean hours over working ages
%     (comparable to Kaplan's 0.44).
% Then form central finite differences at the baseline and report:
%   - the correlation coefficient between dm/dbeta and dm/ds over the GMM
%     moment vector (|corr| near 1 = near-multicollinear = supports
%     nesting; both response vectors are saved for plotting);
%   - the 2x2 elasticity matrix of [p75 wealth; agg hours] wrt
%     [beta; s] (diagonal dominance = the calibration targets separate
%     the two parameters).
%
% Expects the full Kaplan2012.m model workspace (Params, grids, ReturnFn,
% vfoptions/simoptions, jequaloneDist, FnsToEvaluate, Names_i, phi_grid,
% n_phi, n_alpha, ...). Each grid point is a full model solve: expect
% roughly (nBetaGrid+nSGrid-1) x (timevf+timedist+timelcp) runtime.
%
% Caveat (second order for this diagnostic): the jequaloneDist function's
% age-1 hbar distribution (Params.inithbardist) was computed at the
% baseline phi, so scaled-phi solves keep the baseline age-1 hbar mix.
%
% Outputs: printed report, SavedOutput/Kaplan2012_CheckMulticollinearity.mat,
% SavedOutput/Graphs/Kaplan2012_MulticollinearityCheck.png

%% Config
% Re-derive the phi grid from the CURRENT Params rather than importing the workspace phi_grid: that
% variable is from the driver's SETUP call to PhiTransform (initial Ephipow/CVphipow/gamma), so when this
% check runs at an ESTIMATED point the setup grid is stale -- the 2026-10-21 refresh ran all 9 solves on
% a mongrel parameterization (champion everything, setup phi; its "baseline" p75 was 1.50 against the
% champion's true 3.84) before this line existed. Idempotent when Params is already transformed.
[Params_mccbase, phi_grid_mcc, ~] = Kaplan2012_PhiTransform(Params, n_phi, n_alpha, alpha_dist, n_hbar, usehbar, Tauchen_q);

mcc_betastep = 0.01;
mcc_betagrid = Params_mccbase.beta + mcc_betastep*(-2:2);   % 5 points around baseline
mcc_sstep    = 0.1;
mcc_sgrid    = 1 + mcc_sstep*(-2:2);                % E[phi] scalings, 5 points

nB = numel(mcc_betagrid);
nS = numel(mcc_sgrid);
cB = (nB+1)/2;   % baseline index in the beta grid
cS = (nS+1)/2;   % baseline index in the s grid

expCells = 1:(Params.Jr-1);          % model ages of the working life (exp 3:38)

% The driver restricts simoptions.whichstats to mean/median/stddev for
% speed, which drops QuantileCutoffs entirely. Use a local simoptions for
% the LifeCycleProfiles calls here with Mean + quantiles enabled (the 2 in
% slot 6 selects the faster quantile algorithm) and everything else off.
simoptions_mcc = simoptions;
simoptions_mcc.whichstats = [1,0,0,0,0,2,0];
simoptions_mcc.nquantiles = 20;
p75row   = 1 + round(0.75*simoptions_mcc.nquantiles);  % row of QuantileCutoffs at the 75th pctile
mewjWork = Params.mewj(expCells)/sum(Params.mewj(expCells));

% storage: moment vectors and calibration targets along each grid
mcc_nMom   = (numel(expCells)-1) + numel(expCells);   % cons slope (35) + hours (36)
mvec_beta  = nan(mcc_nMom, nB);
mvec_s     = nan(mcc_nMom, nS);
p75_beta   = nan(1, nB);   p75_s   = nan(1, nS);
hours_beta = nan(1, nB);   hours_s = nan(1, nS);

fprintf('CheckMulticollinearity: %d model solves (beta grid %d + Ephi grid %d, shared baseline)\n', ...
        nB+nS-1, nB, nS);

%% Solve loop
mcc_tstart = tic;
for pp = 1:(nB+nS-1)
    % map loop index -> (beta, s): first the beta grid at s=1, then the
    % s grid at baseline beta (skipping its center, already done)
    if pp <= nB
        bval = mcc_betagrid(pp); sval = 1;
    else
        qq = pp - nB;
        qq = qq + (qq >= cS);    % skip the s-grid center
        bval = Params.beta; sval = mcc_sgrid(qq);
    end

    Params_mcc = Params_mccbase;
    Params_mcc.beta = bval;
    Params_mcc.Ephi = sval*Params_mccbase.Ephi;
    for ii = 1:n_phi
        for aa = 1:n_alpha
            Params_mcc.phi.(['phi',num2str(ii),'alpha',num2str(aa)]) = sval*phi_grid_mcc(ii);
        end
    end

    fprintf('CheckMulticollinearity: solve %d/%d (beta=%.3f, Ephi scale=%.2f)\n', ...
            pp, nB+nS-1, bval, sval);
    [~, Policy_mcc] = ValueFnIter_Case1_FHorz_PType(n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,pi_s,ReturnFn,Params_mcc,DiscountFactorParamNames,vfoptions);
    StationaryDist_mcc = StationaryDist_Case1_FHorz_PType(jequaloneDist,AgeWeightsParamNames,PTypeDistParamNames,Policy_mcc,n_d,n_a,n_s,N_j,Names_i,pi_s,Params_mcc,simoptions);
    ACS_mcc = LifeCycleProfiles_FHorz_Case1_PType(StationaryDist_mcc,Policy_mcc,FnsToEvaluate,Params_mcc,n_d,n_a,n_s,N_j,Names_i,d_grid,a_grid,s_grid,simoptions_mcc);

    consMean  = gather(ACS_mcc.consumption.Mean(expCells));
    hoursMean = gather(ACS_mcc.hoursworked.Mean(expCells));
    consSlope = log(consMean(2:end)) - log(consMean(1));    % Kaplan: slope only, cell 1 dropped
    logHours  = log(hoursMean);

    mvec = [consSlope(:); logHours(:)];
    p75  = gather(ACS_mcc.Assets.QuantileCutoffs(p75row, Params.Jr-1)) / Params.avgannualizedwage;
    aggH = sum(mewjWork .* hoursMean);

    if pp <= nB
        mvec_beta(:,pp) = mvec;  p75_beta(pp) = p75;  hours_beta(pp) = aggH;
        if pp == cB   % baseline shared with the s grid
            mvec_s(:,cS) = mvec; p75_s(cS) = p75;     hours_s(cS) = aggH;
        end
    else
        mvec_s(:,qq) = mvec;     p75_s(qq) = p75;     hours_s(qq) = aggH;
    end
end
fprintf('CheckMulticollinearity: solves done in %.1f min\n', toc(mcc_tstart)/60);

%% Finite differences at the baseline and the two verdicts
dm_dbeta = (mvec_beta(:,cB+1) - mvec_beta(:,cB-1)) / (2*mcc_betastep);
dm_ds    = (mvec_s(:,cS+1)    - mvec_s(:,cS-1))    / (2*mcc_sstep);
% Correlation coefficient between the two moment-response vectors (the
% vectors themselves are saved below for plotting)
mcc_corrmat = corrcoef(dm_dbeta, dm_ds);
mcc_corr = mcc_corrmat(1,2);

dP75_dbeta   = (p75_beta(cB+1)   - p75_beta(cB-1))   / (2*mcc_betastep);
dP75_ds      = (p75_s(cS+1)      - p75_s(cS-1))      / (2*mcc_sstep);
dHours_dbeta = (hours_beta(cB+1) - hours_beta(cB-1)) / (2*mcc_betastep);
dHours_ds    = (hours_s(cS+1)    - hours_s(cS-1))    / (2*mcc_sstep);

% Elasticity form (comparable units): d log(target) / d log(param)
mcc_elast = [dP75_dbeta*Params.beta/p75_beta(cB),   dP75_ds/p75_s(cS); ...
             dHours_dbeta*Params.beta/hours_beta(cB), dHours_ds/hours_s(cS)];

fprintf('\n===== Multicollinearity check: Kaplan''s nested-calibration claim =====\n');
fprintf('GMM moment vector (means-only target set, %d moments):\n', mcc_nMom);
fprintf('  corr( dm/dbeta , dm/dE[phi] ) = %.3f\n', mcc_corr);
fprintf('  (|corr| near 1: the two parameters move the GMM moments in nearly the\n');
fprintf('   same pattern -> hard to distinguish from those moments alone.\n');
fprintf('   The two response vectors dm_dbeta and dm_ds are saved in\n');
fprintf('   SavedOutput/Kaplan2012_CheckMulticollinearity.mat for plotting.)\n');
fprintf('Calibration targets, elasticity matrix [rows: p75 wealth at Jr-1, agg hours; cols: beta, E[phi] scale]:\n');
fprintf('  %8.3f  %8.3f\n', mcc_elast(1,1), mcc_elast(1,2));
fprintf('  %8.3f  %8.3f\n', mcc_elast(2,1), mcc_elast(2,2));
fprintf('  diagonal dominance: |diag| / |offdiag| = %.2f (row 1), %.2f (row 2)\n', ...
        abs(mcc_elast(1,1))/max(abs(mcc_elast(1,2)),1e-12), ...
        abs(mcc_elast(2,2))/max(abs(mcc_elast(2,1)),1e-12));
% Data-driven verdict (the old canned "strong diagonal" caption misdescribed the 2026-10-22 champion-point
% result, where the hours row is dominated by beta: dominance 0.10 on row 2)
if abs(mcc_elast(1,1))/max(abs(mcc_elast(1,2)),1e-12)>1 && abs(mcc_elast(2,2))/max(abs(mcc_elast(2,1)),1e-12)>1
    fprintf('  (strong diagonal: beta pins the wealth target, E[phi] pins hours -> the\n');
    fprintf('   nested 1-D root-finds are well posed)\n');
else
    fprintf('  (an OFF-diagonal dominates: the nested 1-D root-finds would be contaminated\n');
    fprintf('   across targets at this point -> the merged/joint estimation is the safer design)\n');
end
fprintf('Baseline levels: p75 wealth/avgannualizedwage = %.2f (Kaplan target 3.52), agg hours = %.3f (Kaplan target 0.44)\n', ...
        p75_beta(cB), hours_beta(cB));

%% Figure and save
figure_c = figure_c+1;
figure(figure_c); clf
set(gcf,'Position',[100 100 900 700]);
subplot(2,2,1); plot(mcc_betagrid, p75_beta, 'k-o'); grid on
xlabel('beta'); title('p75 assets at Jr-1 (avg-wage units) vs beta')
subplot(2,2,2); plot(mcc_sgrid, p75_s, 'k-o'); grid on
xlabel('E[phi] scale'); title('p75 assets vs E[phi] scale')
subplot(2,2,3); plot(mcc_betagrid, hours_beta, 'k-o'); grid on
xlabel('beta'); title('Aggregate hours vs beta')
subplot(2,2,4); plot(mcc_sgrid, hours_s, 'k-o'); grid on
xlabel('E[phi] scale'); title('Aggregate hours vs E[phi] scale')
if ~exist('./SavedOutput/Graphs','dir'), mkdir('./SavedOutput/Graphs'); end
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_MulticollinearityCheck.png');

% dm_dbeta and dm_ds are the two moment-response vectors (length
% mcc_nMom: consumption-slope cells then log-hours cells) -- kept for
% plotting, e.g. plot(dm_dbeta) hold on plot(dm_ds), or scatter(dm_dbeta,dm_ds)
save ./SavedOutput/Kaplan2012_CheckMulticollinearity.mat mcc_betagrid mcc_sgrid ...
    mvec_beta mvec_s p75_beta p75_s hours_beta hours_s ...
    dm_dbeta dm_ds mcc_corr mcc_elast

% Write the LaTeX input consumed by the appendix of
% LatexDoc/App_Kaplan2012.tex (IIJ-style fprintf-to-tex, so the appendix
% numbers refresh automatically every time this check runs)
if ~exist('./SavedOutput/LatexInputs','dir'), mkdir('./SavedOutput/LatexInputs'); end
FID=fopen('./SavedOutput/LatexInputs/Kaplan2012_MulticollinearityCheck.tex','w');
fprintf(FID,'%% Auto-generated by Kaplan2012_CheckMulticollinearityClaim.m -- do not edit by hand \n');
fprintf(FID,'Correlation of the GMM-moment response vectors (%d means-only moments): $\\mathrm{corr}(dm/d\\beta,\\, dm/dE[\\varphi]) = %.3f$. \\\\[2mm] \n', mcc_nMom, mcc_corr);
fprintf(FID,'Elasticity matrix of the calibration targets (central differences at the baseline): \\\\[1mm] \n');
fprintf(FID,'\\begin{tabular}{lcc} \\hline\\hline \n');
fprintf(FID,' & $\\beta$ & $E[\\varphi]$ scale \\\\ \\hline \n');
fprintf(FID,'p75 assets at $J_r{-}1$ & %8.2f & %8.3f \\\\ \n', mcc_elast(1,1), mcc_elast(1,2));
fprintf(FID,'aggregate hours        & %8.3f & %8.3f \\\\ \\hline\\hline \n', mcc_elast(2,1), mcc_elast(2,2));
fprintf(FID,'\\end{tabular} \\\\[2mm] \n');
fprintf(FID,'Baseline levels: p75 assets at $J_r{-}1$ = %.3f (K2012 target 3.52); aggregate hours = %.3f (K2012 target 0.44). \\\\ \n', p75_beta(cB), hours_beta(cB));
fprintf(FID,'Grids: $\\beta \\in [%.2f, %.2f]$ (%d points), $E[\\varphi]$ scale $\\in [%.1f, %.1f]$ (%d points). \n', ...
        mcc_betagrid(1), mcc_betagrid(end), nB, mcc_sgrid(1), mcc_sgrid(end), nS);
fclose(FID);

fprintf('CheckMulticollinearity: wrote SavedOutput/Kaplan2012_CheckMulticollinearity.mat, Graphs/Kaplan2012_MulticollinearityCheck.png, and LatexInputs/Kaplan2012_MulticollinearityCheck.tex\n');
