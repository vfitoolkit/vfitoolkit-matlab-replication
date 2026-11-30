% Kaplan2012_Figures
%
% Replication versions of Kaplan (2012) Figures 1 and 2.
%   Figure 1: first moments  -- (a) mean log consumption (CEX),
%                               (b) mean log hours (PSID)
%   Figure 2: second moments -- (a) variance log consumption (CEX),
%                               (b) variance log hours (PSID)
% All panels are plotted against potential labor market experience
% (Kaplan's life-cycle variable, range 3-38, axis drawn 0-40).
%
% Style follows the paper: the data are the thick dashed line; the thin
% dotted lines are the 95% bootstrap confidence bands (drawn automatically
% when SavedOutput/Kaplan2012_BootstrapMoments.mat exists -- run
% Kaplan2012_BootstrapMoments to produce it). The model-fit lines (solid:
% means-only estimation; dashed: means+variances) get added once the
% model has been estimated -- placeholder marked below.
%
% Conventions (Kaplan pg 481 and Appendix B):
%   - mean log consumption is normalized to zero at experience level 3
%     (the model cannot be expected to match the level; also our
%     regression level depends on the reference educ-year cell);
%   - mean log hours is expressed relative to the time endowment of 5200
%     annual hours (the hours screen upper bound), i.e. log(hours/5200);
%   - variances of logs are normalization-invariant and plotted directly.
%
% Reads  ./SavedOutput/Kaplan2012_TargetMoments_CEX.mat, Kaplan2012_TargetMoments_PSID.mat
% Writes ./SavedOutput/Graphs/Kaplan2012_Fig1.png, Kaplan2012_Fig2.png

load ./SavedOutput/Kaplan2012_TargetMoments_CEX.mat  TargetMoments_CEX
load ./SavedOutput/Kaplan2012_TargetMoments_PSID.mat TargetMoments_PSID

% Model-fit overlay (solid line), drawn when the model profiles at the estimated parameters exist
% (produced by the dofitoutputs section of Kaplan2012.m); data-only otherwise
hasFit = exist('./SavedOutput/Kaplan2012_ModelFit_Table1col1.mat','file')==2;
if hasFit
    load('./SavedOutput/Kaplan2012_ModelFit_Table1col1.mat','ModelFit');
    fprintf('Kaplan2012_Figures: overlaying model fit (%s)\n',ModelFit.label);
else
    fprintf('Kaplan2012_Figures: no model-fit file yet, drawing data only\n');
end

expRange = 3:38;
idx      = expRange - 2;    % experience -> position in the N_j=66 vectors
Hbar     = 5200;            % annual time endowment (hours screen upper bound)

% --- pull the four data profiles ---------------------------------------
meanConsData = TargetMoments_CEX.AgeConditionalStats.consumption.Mean(idx);
varConsData  = TargetMoments_CEX.AgeConditionalStats.consumption.Variance(idx);
meanHrsData  = TargetMoments_PSID.AgeConditionalStats.hoursworked.Mean(idx) - log(Hbar);
varHrsData   = TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(idx);

% Normalize mean log consumption to zero at experience level 3 (Kaplan
% pg 481). If the exp-3 cell is empty (dropped by minObsPerCell), fall
% back to the first populated cell and say so.
normIdx = find(expRange==3);
if isnan(meanConsData(normIdx))
    normIdx = find(~isnan(meanConsData), 1);
    fprintf('Kaplan2012_Figures: exp-3 consumption cell empty; normalizing at exp %d instead\n', ...
            expRange(normIdx));
end
meanConsData = meanConsData - meanConsData(normIdx);

% --- 95% CI bands from the bootstrap (thin dotted), if available -------
% Kaplan2012_BootstrapMoments saves the raw per-draw profiles (figDraws),
% so each transform applied to the data line is applied per draw before
% taking percentiles: the consumption mean is normalized at the same
% experience cell, and the hours mean is shifted by -log(Hbar).
hasCI = exist('./SavedOutput/Kaplan2012_BootstrapMoments.mat','file')==2;
if hasCI
    load('./SavedOutput/Kaplan2012_BootstrapMoments.mat','figDraws');
    consMeanBand  = figbandprctile(figDraws.consMean - figDraws.consMean(normIdx,:));
    consVarBand   = figbandprctile(figDraws.consVar);
    hoursMeanBand = figbandprctile(figDraws.hoursMean - log(Hbar));
    hoursVarBand  = figbandprctile(figDraws.hoursVar);
end

% --- Figure 1: first moments -------------------------------------------
figure(1); clf
set(gcf,'Position',[100 100 900 380]);

subplot(1,2,1)
plot(expRange, meanConsData, 'k--', 'LineWidth', 2)
hold on
if hasCI
    plot(expRange, consMeanBand, 'k:', 'LineWidth', 0.5, 'HandleVisibility','off')
end
if hasFit % model mean log consumption, normalized at the same experience cell as the data
    plot(expRange, ModelFit.meanlogcons - ModelFit.meanlogcons(normIdx), 'b-', 'LineWidth', 1.5)
end
hold off
xlim([0 40]); grid on
xlabel('Experience')
title('(a) Mean log consumption')
if hasFit, legend('Data','Model','Location','northwest'), else, legend('Data','Location','northwest'), end

subplot(1,2,2)
plot(expRange, meanHrsData, 'k--', 'LineWidth', 2)
hold on
if hasCI
    plot(expRange, hoursMeanBand, 'k:', 'LineWidth', 0.5, 'HandleVisibility','off')
end
if hasFit % model mean log hours|working is log ANNUAL hours; same -log(Hbar) shift as the data
    plot(expRange, ModelFit.meanloghours - log(Hbar), 'b-', 'LineWidth', 1.5)
end
hold off
xlim([0 40]); grid on
xlabel('Experience')
title('(b) Mean log hours')
if hasFit, legend('Data','Model','Location','south'), else, legend('Data','Location','south'), end

if ~exist('./SavedOutput/Graphs','dir'), mkdir('./SavedOutput/Graphs'); end
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig1.png');

% --- Figure 2: second moments ------------------------------------------
figure(2); clf
set(gcf,'Position',[100 100 900 380]);

subplot(1,2,1)
plot(expRange, varConsData, 'k--', 'LineWidth', 2)
hold on
if hasCI
    plot(expRange, consVarBand, 'k:', 'LineWidth', 0.5, 'HandleVisibility','off')
end
if hasFit % variances of logs are normalization-invariant, plotted directly
    plot(expRange, ModelFit.varlogcons, 'b-', 'LineWidth', 1.5)
end
hold off
xlim([0 40]); grid on
xlabel('Experience')
title('(a) Variance log consumption')
if hasFit, legend('Data','Model','Location','northwest'), else, legend('Data','Location','northwest'), end

subplot(1,2,2)
plot(expRange, varHrsData, 'k--', 'LineWidth', 2)
hold on
if hasCI
    plot(expRange, hoursVarBand, 'k:', 'LineWidth', 0.5, 'HandleVisibility','off')
end
if hasFit
    plot(expRange, ModelFit.varloghours, 'b-', 'LineWidth', 1.5)
end
hold off
xlim([0 40]); grid on
xlabel('Experience')
title('(b) Variance log hours')
if hasFit, legend('Data','Model','Location','north'), else, legend('Data','Location','north'), end

saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig2.png');

fprintf('Kaplan2012_Figures: wrote SavedOutput/Graphs/Kaplan2012_Fig1.png and Kaplan2012_Fig2.png\n');

% --- Figure 3: features of the hours distribution over the life cycle (CPS)
% Built by Kaplan2012_EmpiricalMoments_CPS (by age, raw logs, males); six
% panels as in Kaplan's figure
load('./SavedOutput/Kaplan2012_CPSFigure3.mat','CPSFigure3')
a3 = CPSFigure3.ages;
figure(3); clf
set(gcf,'Position',[100 100 900 1100]);
subplot(3,2,1)
plot(a3, CPSFigure3.varBySubgroup', 'LineWidth', 1.2)
xlim([a3(1)-1 a3(end)+1]); grid on
xlabel('Age')
title('(a) By subgroup')
legend(CPSFigure3.subgroupName,'Location','northeast','FontSize',7)
subplot(3,2,2)
plot(a3, CPSFigure3.varTotal, 'k-', 'LineWidth', 1.5)
hold on
plot(a3, CPSFigure3.varWithin, 'b-.', 'LineWidth', 1.5)
plot(a3, CPSFigure3.varBetween, 'r--', 'LineWidth', 1.5)
hold off
xlim([a3(1)-1 a3(end)+1]); grid on
xlabel('Age')
title('(b) Within/between group decomposition')
legend('Total variance','Within group variance','Between group variance','Location','northeast','FontSize',7)
subplot(3,2,3)
plot(a3, CPSFigure3.withinChange, 'k-', 'LineWidth', 1.5)
hold on
plot(a3, CPSFigure3.compositionEffect, 'r--', 'LineWidth', 1.5)
plot(a3, CPSFigure3.varianceEffect, 'b-.', 'LineWidth', 1.5)
hold off
xlim([a3(1)-1 a3(end)+1]); grid on
xlabel('Age')
title('(c) Effect of compositional bias')
legend('Total within group variance','Effect of composition','Effect of variance','Location','southwest','FontSize',7)
subplot(3,2,4)
plot(a3, CPSFigure3.varTotal, 'k-', 'LineWidth', 1.5)
hold on
plot(a3, CPSFigure3.varWeeks, 'b-.', 'LineWidth', 1.5)
plot(a3, CPSFigure3.varHoursPerWeek, 'r--', 'LineWidth', 1.5)
plot(a3, CPSFigure3.twoCovWeeksHoursPerWeek, 'g:', 'LineWidth', 1.5)
hold off
xlim([a3(1)-1 a3(end)+1]); grid on
xlabel('Age')
title('(d) Hours per week vs weeks per year')
legend('Annual hours','Weeks per year','Usual hours per week','2 x covariance','Location','northeast','FontSize',7)
subplot(3,2,5)
plot(a3, CPSFigure3.corrWeeksHoursPerWeek, 'k-', 'LineWidth', 1.5)
xlim([a3(1)-1 a3(end)+1]); ylim([0 0.5]); grid on
xlabel('Age')
title('(e) Correlation: log weeks, log hours per week')
subplot(3,2,6)
plot(a3, CPSFigure3.ratio9050, 'k-', 'LineWidth', 1.5)
hold on
plot(a3, CPSFigure3.ratio5010, 'r--', 'LineWidth', 1.5)
hold off
xlim([a3(1)-1 a3(end)+1]); grid on
xlabel('Age')
title('(f) 90-50, 50-10 ratios')
legend('90-50 ratio','50-10 ratio','Location','north','FontSize',7)
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig3.png');

% --- Figure 4: weeks unemployed during the year (PSID) -----------------
% (a) fraction of heads with at least one week unemployed, (b) mean and
% standard deviation of weeks unemployed among them; raw (not residualized),
% by potential experience (Kaplan2012_PSIDMomentsFromPanel, Step 5e)
figure(4); clf
set(gcf,'Position',[100 100 900 380]);
subplot(1,2,1)
plot(expRange, TargetMoments_PSID.CustomModelStats.weeksunemp_fracpos(idx), 'k-', 'LineWidth', 2)
xlim([0 40]); grid on
xlabel('Experience')
title('(a) Share with at least 1 week unemployed')
subplot(1,2,2)
plot(expRange, TargetMoments_PSID.CustomModelStats.weeksunemp_meanpos(idx), 'b-', 'LineWidth', 1.5)
hold on
plot(expRange, TargetMoments_PSID.CustomModelStats.weeksunemp_sdpos(idx), 'r:', 'LineWidth', 1.5)
hold off
xlim([0 40]); ylim([0 25]); grid on
xlabel('Experience')
title('(b) Weeks unemployed, if at least 1')
legend('Mean weeks unemployed','St dev weeks unemployed','Location','north')
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig4.png');

% --- Figure 10: wage/hours distribution in the CEX and the PSID ----------
% variances of residual log wage and log hours, and their covariance, by
% experience: PSID (dashed) against CEX (solid). The CEX wage needs the
% head's earnings, which BLS PUMD lacks for 1984-88, so the CEX wage
% moments use the other survey years.
figure(10); clf
set(gcf,'Position',[100 100 900 760]);
f10psid = {TargetMoments_PSID.AgeConditionalStats.wage.Variance(idx), ...
           TargetMoments_PSID.AgeConditionalStats.hoursworked.Variance(idx), ...
           TargetMoments_PSID.CustomModelStats.wage_hoursworked_cov(idx)};
f10cex  = {TargetMoments_CEX.CustomModelStats.logwage_var(idx), ...
           TargetMoments_CEX.CustomModelStats.loghours_var(idx), ...
           TargetMoments_CEX.CustomModelStats.logwage_loghours_cov(idx)};
f10title = {'(a) Variance log wage','(b) Variance log hours','(c) Covariance log wages, log hours'};
for kk=1:3
    subplot(2,2,kk)
    plot(expRange, f10psid{kk}, 'k--', 'LineWidth', 1.5)
    hold on
    plot(expRange, f10cex{kk}, 'b-', 'LineWidth', 1.5)
    hold off
    xlim([0 40]); grid on
    xlabel('Experience')
    title(f10title{kk})
    if kk==1, legend('PSID','CEX','Location','northwest'), end
end
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig10.png');

fprintf('Kaplan2012_Figures: wrote SavedOutput/Graphs/Kaplan2012_Fig4.png and Kaplan2012_Fig10.png\n');

% --- Figures 11-13: sensitivity of the life-cycle profiles (Appendix C) ----
% Profiles from Kaplan2012_DataSensitivity; nine panels in Kaplan's order
load('./SavedOutput/Kaplan2012_DataSensitivity.mat','DataSensitivity')
xds = DataSensitivity.expRange;
dsPanelTitle = {'(a) Mean log wage','(b) Mean log hours','(c) Mean log consumption', ...
                '(d) Variance log wage','(e) Variance log hours','(f) Variance log consumption', ...
                '(g) Covariance log wage, log hours','(h) Covariance log hours, log consumption', ...
                '(i) Covariance log wages, log consumption'};
dsFigs = {11, {'single','twoearner','full'}, {'Single','Married','Full'}, 'Experience'; ...
          12, {'single','age'}, {'Potential experience','Age (minus 19)'}, 'Experience / age-19'; ...
          13, {'timeeffects','cohorteffects','raw'}, {'Time effects','Cohort effects','Raw'}, 'Experience'};
dsStyle = {'k--','b-','r:'};
for ff=1:size(dsFigs,1)
    figure(dsFigs{ff,1}); clf
    set(gcf,'Position',[100 100 1100 1000]);
    for pp=1:numel(DataSensitivity.statNames)
        subplot(3,3,pp)
        hold on
        for ll=1:numel(dsFigs{ff,2})
            yds = DataSensitivity.(dsFigs{ff,2}{ll}).(DataSensitivity.statNames{pp});
            if pp==1, yds = yds - yds(1); end      % mean log wage relative to the first cell, as Kaplan plots it
            if pp==2, yds = yds - log(Hbar); end   % mean log hours relative to the time endowment, as in Figure 1
            plot(xds, yds, dsStyle{ll}, 'LineWidth', 1.5)
        end
        hold off
        xlim([0 40]); grid on; box on
        xlabel(dsFigs{ff,4})
        title(dsPanelTitle{pp},'FontSize',9)
        if pp==1, legend(dsFigs{ff,3},'Location','northwest','FontSize',7), end
    end
    saveas(gcf,sprintf('./SavedOutput/Graphs/Kaplan2012_Fig%i.png',dsFigs{ff,1}));
end

% --- Figure 14: consumption definitions (CEX) ----------------------------
eqStat = {'meanlogcons','varlogcons'};
eqTitle = {'(a) Mean log consumption','(b) Variance log consumption'};
figure(14); clf
set(gcf,'Position',[100 100 900 380]);
consDefLabel = {'Non-durables','Non-durables plus services from durables','Total expenditure'};
consDefStyle = {'k--','r:','b-'}; % as Kaplan plots them
for pp=1:2
    subplot(1,2,pp)
    hold on
    for ss=1:numel(DataSensitivity.consDefNames)
        plot(xds, DataSensitivity.consdef.(DataSensitivity.consDefNames{ss}).(eqStat{pp}), consDefStyle{ss}, 'LineWidth', 1.5)
    end
    hold off
    xlim([0 40]); grid on; box on
    xlabel('Experience')
    title(eqTitle{pp})
    if pp==1, legend(consDefLabel,'Location','northwest','FontSize',7), end
end
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig14.png');

% --- Figure 15: equivalence scales (CEX) --------------------------------
figure(15); clf
set(gcf,'Position',[100 100 900 380]);
scaleLabel = {'Raw','Deaton-Paxson','Slesnick-Ulker','OECD','OECD-modified','Square root'};
scaleStyle = {'b-','k--','r-.','m-','g:','c-'};
for pp=1:2
    subplot(1,2,pp)
    hold on
    for ss=1:numel(DataSensitivity.scaleNames)
        plot(xds, DataSensitivity.equivscale.(DataSensitivity.scaleNames{ss}).(eqStat{pp}), scaleStyle{ss}, 'LineWidth', 1.5)
    end
    hold off
    xlim([0 40]); grid on; box on
    xlabel('Experience')
    title(eqTitle{pp})
    if pp==1, legend(scaleLabel,'Location','northwest','FontSize',7), end
end
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig15.png');

fprintf('Kaplan2012_Figures: wrote SavedOutput/Graphs/Kaplan2012_Fig11-15.png\n');

% --- Figure 16: fit of the estimated wage process (year effects) ---------
% From Kaplan2012_WageProcess, specification 1 (year effects in the first stage, experience quartic in the
% transitory variance)
load('./SavedOutput/Kaplan2012_WageProcess.mat','WageProcess')
WP1 = WageProcess.spec1;
figure(16); clf
set(gcf,'Position',[100 100 900 760]);
subplot(2,2,1)
plot(WageProcess.expRange, WP1.varData, 'k--', 'LineWidth', 1.5)
hold on
plot(WageProcess.expRange, WP1.varModel, 'b-', 'LineWidth', 1.5)
hold off
xlim([0 40]); grid on
xlabel('Experience')
title('(a) Variance of log wages by experience')
legend('Data','Model','Location','northwest')
subplot(2,2,2)
plot(WageProcess.lags(1:11), WP1.acData(1:11), 'k--', 'LineWidth', 1.5)   % lags 0-10, as in Kaplan's figure
hold on
plot(WageProcess.lags(1:11), WP1.acModel(1:11), 'b-', 'LineWidth', 1.5)
hold off
xlim([0 10]); grid on
xlabel('Lag (years)')
title('(b) Average autocovariance function')
legend('Data','Model','Location','northeast')
subplot(2,2,3)
plot(WageProcess.expRange, WP1.vepsByExp, 'b-', 'LineWidth', 1.5)
xlim([0 40]); grid on
xlabel('Experience')
title('(c) Experience effects in transitory variance')
subplot(2,2,4)
plot(WageProcess.expRange, WP1.decompAlpha + WP1.decompPersistent + WP1.decompTransitory, 'k-', 'LineWidth', 1.5)
hold on
plot(WageProcess.expRange, WP1.decompAlpha, 'g-.', 'LineWidth', 1.5)
plot(WageProcess.expRange, WP1.decompPersistent, 'b--', 'LineWidth', 1.5)
plot(WageProcess.expRange, WP1.decompTransitory, 'r:', 'LineWidth', 1.5)
hold off
xlim([0 40]); grid on
xlabel('Experience')
title('(d) Decomposition of wage variance')
legend('Total','Fixed effect','Persistent','Transitory','Location','northwest')
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig16.png');
fprintf('Kaplan2012_Figures: wrote SavedOutput/Graphs/Kaplan2012_Fig16.png\n');


% ====================================================================
%  Local helpers
% ====================================================================

function band = figbandprctile(X)
% 2.5/97.5 percentiles along dim 2 (MATLAB prctile convention: order
% stats at 100*(0.5:m-0.5)/m, linear interpolation, clamped tails),
% NaN-omitting. Local implementation to avoid a Statistics Toolbox
% dependency.
pvec = [2.5 97.5];
n = size(X,1);
band = nan(n, numel(pvec));
for ii = 1:n
    x = sort(X(ii, ~isnan(X(ii,:))));
    m = numel(x);
    if m==0, continue, end
    if m==1, band(ii,:) = x; continue, end
    pos = 100*((0.5:1:m-0.5)/m);
    for pp = 1:numel(pvec)
        if pvec(pp)<=pos(1)
            band(ii,pp) = x(1);
        elseif pvec(pp)>=pos(end)
            band(ii,pp) = x(m);
        else
            band(ii,pp) = interp1(pos, x, pvec(pp), 'linear');
        end
    end
end
end
