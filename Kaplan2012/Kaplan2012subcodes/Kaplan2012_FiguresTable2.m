% Kaplan2012_FiguresTable2
%
% Replication versions of Kaplan (2012) Figures 5-9, the fit of the time-endowment-shock model of his
% Table 2. Style follows Kaplan2012_Figures (Figures 1-2): data = thick black dashed line, 95% bootstrap
% band = thin black dotted lines, model lines in colour.
%   Figure 5: means     -- (a) mean log consumption, (b) mean log hours
%   Figure 6: variances -- (a) variance log consumption, (b) variance log hours
%             lines: no time-endowment shocks (Table 1 column 3), chi estimated (Table 2 column 1),
%             lazy types (Table 2 column 2); all target means and variances
%   Figure 7: covariances -- (a) log wage & log hours, (b) log consumption & log hours,
%             (c) log wage & log consumption; lines: chi estimated, matching means and variances
%             (Table 2 column 1) and matching covariances too (Table 2 column 3)
%   Figure 8: intensive/extensive margins -- variance log hbar, variance log h, cov(log h, log hbar);
%             top row chi estimated (columns 1 and 3), bottom row lazy types (columns 2 and 4)
%   Figure 9: wealth distribution -- (a) fraction with assets <= 0, (b) variance log wealth | wealth>0,
%             (c) cov(log wealth, log wage), (d) cov(log wealth, log hours), (e) Gini of wealth;
%             lines: Table 2 columns 1 and 2
%
% Sources. Figures 5-6 and the Table-2-column-3 line of Figure 7 are the estimations' own final model
% moments (estsummary.currentmomentvec), so they need no model solve. The other lines come from
% Kaplan2012_ModelFit_Table2col<c>.mat, written by the dofitoutputs_t2 block of Kaplan2012.m; each is
% drawn when its file exists. The variance and covariance lines are the model moments as targeted (the
% estimated measurement-error variances included, see Kaplan2012_EstimCustomStats). Figure 8's data lines
% are the PSID weeks-unemployed profiles (Kaplan2012_PSIDMomentsFromPanel, Step 5d).
%
% Reads  ./SavedOutput/Kaplan2012_Estimation_Table1col3.mat, Kaplan2012_Estimation_Table2col1..4.mat,
%        Kaplan2012_BootstrapMoments.mat, Kaplan2012_TargetMoments_PSID.mat,
%        Kaplan2012_ModelFit_Table2col1..4.mat (optional)
% Writes ./SavedOutput/Graphs/Kaplan2012_Fig5.png ... Kaplan2012_Fig9.png

expRange = 3:38;
Hbar     = 5200; % annual time endowment, as in Kaplan2012_Figures

% --- data and model moment vectors in the stage-3 estimation layout -------------------------------
% rows 1:36 mean log hours | working, 37 p75 wealth, 38:72 consumption slope (cells 2:36 minus cell 1),
% 73:108 var log consumption, 109:144 var log hours, 145:180 cov(log wage, log hours),
% 181:216 cov(log cons, log wage), 217:252 cov(log cons, log hours); stages 1-2 are leading sub-vectors
load('./SavedOutput/Kaplan2012_Estimation_Table1col3.mat','estsummary_col3')
load('./SavedOutput/Kaplan2012_Estimation_Table2col1.mat','estsummary_t2c1')
load('./SavedOutput/Kaplan2012_Estimation_Table2col2.mat','estsummary_t2c2')
load('./SavedOutput/Kaplan2012_Estimation_Table2col3.mat','estsummary_t2c3')
load('./SavedOutput/Kaplan2012_Estimation_Table2col4.mat','estsummary_t2c4')
datavec = estsummary_t2c3.targetmomentvec(:);
m_t1c3  = estsummary_col3.currentmomentvec(:);
m_t2c1  = estsummary_t2c1.currentmomentvec(:);
m_t2c2  = estsummary_t2c2.currentmomentvec(:);
m_t2c3  = estsummary_t2c3.currentmomentvec(:);
if max(abs(datavec(1:144)-estsummary_t2c1.targetmomentvec(:)))>1e-12 || max(abs(datavec(1:144)-estsummary_col3.targetmomentvec(:)))>1e-12
    error('Kaplan2012_FiguresTable2: the estimations were run against different data vectors')
end

% bootstrap draws in the same layout, for the 95% bands (2.5/97.5 percentiles, MATLAB prctile convention,
% NaN-omitting; written out here to avoid a Statistics Toolbox dependency)
load('./SavedOutput/Kaplan2012_BootstrapMoments.mat','momentDrawsEstim','keptMaskEstim','momentDraws','momentlabels')
drawsE = momentDrawsEstim(keptMaskEstim,:);
bandE  = nan(size(drawsE,1),2);
for ii=1:size(drawsE,1)
    x = sort(drawsE(ii,~isnan(drawsE(ii,:))));
    m = numel(x);
    if m==0, continue, end
    pos = 100*((0.5:1:m-0.5)/m);
    for pp=1:2
        pv = 2.5+95*(pp-1);
        if m==1 || pv<=pos(1)
            bandE(ii,pp) = x(1);
        elseif pv>=pos(end)
            bandE(ii,pp) = x(m);
        else
            bandE(ii,pp) = interp1(pos,x,pv,'linear');
        end
    end
end

% --- optional model-fit files from dofitoutputs_t2 ------------------------------------------------
hasFit = false(1,4);
Fit = cell(1,4);
for cc=1:4
    fitfile = sprintf('./SavedOutput/Kaplan2012_ModelFit_Table2col%i.mat',cc);
    if exist(fitfile,'file')==2
        load(fitfile,'ModelFit_t2');
        Fit{cc} = ModelFit_t2;
        hasFit(cc) = true;
    end
end
fprintf('Kaplan2012_FiguresTable2: model-fit files found for Table 2 columns: %s\n',mat2str(find(hasFit)))

if ~exist('./SavedOutput/Graphs','dir'), mkdir('./SavedOutput/Graphs'); end

% --- Figure 5: means -----------------------------------------------------------------------------
figure(5); clf
set(gcf,'Position',[100 100 900 380]);
subplot(1,2,1) % mean log consumption, zero at experience 3 (the slope target's cell 1)
plot(expRange,[0;datavec(38:72)],'k--','LineWidth',2)
hold on
plot(expRange,[0 0; bandE(38:72,:)],'k:','LineWidth',0.5,'HandleVisibility','off')
plot(expRange,[0;m_t1c3(38:72)],'b-','LineWidth',1.5)
plot(expRange,[0;m_t2c1(38:72)],'r-.','LineWidth',1.5)
plot(expRange,[0;m_t2c2(38:72)],'c--','LineWidth',1.5)
hold off
xlim([0 40]); grid on
xlabel('Experience')
title('(a) Mean log consumption')
legend('Data','No unemployment','With unemployment: estimate \chi','With unemployment: lazy types','Location','northwest')
subplot(1,2,2) % mean log hours | working, relative to the time endowment
plot(expRange,datavec(1:36)-log(Hbar),'k--','LineWidth',2)
hold on
plot(expRange,bandE(1:36,:)-log(Hbar),'k:','LineWidth',0.5,'HandleVisibility','off')
plot(expRange,m_t1c3(1:36)-log(Hbar),'b-','LineWidth',1.5)
plot(expRange,m_t2c1(1:36)-log(Hbar),'r-.','LineWidth',1.5)
plot(expRange,m_t2c2(1:36)-log(Hbar),'c--','LineWidth',1.5)
hold off
xlim([0 40]); grid on
xlabel('Experience')
title('(b) Mean log hours')
legend('Data','No unemployment','With unemployment: estimate \chi','With unemployment: lazy types','Location','south')
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig5.png');

% --- Figure 6: variances -------------------------------------------------------------------------
figure(6); clf
set(gcf,'Position',[100 100 900 380]);
subplot(1,2,1)
plot(expRange,datavec(73:108),'k--','LineWidth',2)
hold on
plot(expRange,bandE(73:108,:),'k:','LineWidth',0.5,'HandleVisibility','off')
plot(expRange,m_t1c3(73:108),'b-','LineWidth',1.5)
plot(expRange,m_t2c1(73:108),'r-.','LineWidth',1.5)
plot(expRange,m_t2c2(73:108),'c--','LineWidth',1.5)
hold off
xlim([0 40]); grid on
xlabel('Experience')
title('(a) Variance log consumption')
legend('Data','No unemployment','With unemployment: estimate \chi','With unemployment: lazy types','Location','northwest')
subplot(1,2,2)
plot(expRange,datavec(109:144),'k--','LineWidth',2)
hold on
plot(expRange,bandE(109:144,:),'k:','LineWidth',0.5,'HandleVisibility','off')
plot(expRange,m_t1c3(109:144),'b-','LineWidth',1.5)
plot(expRange,m_t2c1(109:144),'r-.','LineWidth',1.5)
plot(expRange,m_t2c2(109:144),'c--','LineWidth',1.5)
hold off
xlim([0 40]); grid on
xlabel('Experience')
title('(b) Variance log hours')
legend('Data','No unemployment','With unemployment: estimate \chi','With unemployment: lazy types','Location','north')
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig6.png');

% --- Figure 7: covariances (chi variant) ---------------------------------------------------------
% panels in Kaplan's order: (a) wage-hours, (b) consumption-hours, (c) wage-consumption
figure(7); clf
set(gcf,'Position',[100 100 900 760]);
covrows  = {145:180, 217:252, 181:216};
covfield = {'covwh','covch','covcw'};
covtitle = {'(a) Covariance log wages, log hours','(b) Covariance log consumption, log hours','(c) Covariance log wages, log consumption'};
for kk=1:3
    subplot(2,2,kk)
    plot(expRange,datavec(covrows{kk}),'k--','LineWidth',2)
    hold on
    plot(expRange,bandE(covrows{kk},:),'k:','LineWidth',0.5,'HandleVisibility','off')
    legtext = {'Data'};
    if hasFit(1)
        plot(expRange,Fit{1}.(covfield{kk}),'r-','LineWidth',1.5)
        legtext = [legtext,{'Match means and variances'}]; %#ok<AGROW>
    end
    plot(expRange,m_t2c3(covrows{kk}),'g-.','LineWidth',1.5)
    legtext = [legtext,{'Match covariances too'}]; %#ok<AGROW>
    hold off
    xlim([0 40]); grid on
    xlabel('Experience')
    title(covtitle{kk})
    legend(legtext,'Location','best')
end
saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig7.png');

% --- Figure 8: intensive and extensive margins ----------------------------------------------------
% Data: the PSID weeks-unemployed profiles of Kaplan2012_PSIDMomentsFromPanel (Step 5d), with bands from the
% bootstrap draws
if any(hasFit)
    load('./SavedOutput/Kaplan2012_TargetMoments_PSID.mat','TargetMoments_PSID')
    d8data  = {TargetMoments_PSID.CustomModelStats.loghbar_var(1:36), ...
               TargetMoments_PSID.CustomModelStats.logusualhours_var(1:36), ...
               TargetMoments_PSID.CustomModelStats.logusualhours_loghbar_cov(1:36)};
    d8label = {'CMS.loghbar_var','CMS.logusualhours_var','CMS.logusualhours_loghbar_cov'};
    figure(8); clf
    set(gcf,'Position',[100 100 900 1100]);
    m8field = {'varloghbar','varlogh_intensive','covloghbarlogh'};
    m8title = {'Variance of log $\bar{h}$','Variance of log $h$','Covariance log $h$, log $\bar{h}$'};
    panelletters = 'abcdef';
    for rr=1:2 % row 1: chi variant (columns 1, 3); row 2: lazy types (columns 2, 4)
        for kk=1:3
            % bootstrap band for this profile: rows labelled <label>(j=1)..(j=36) of the full draw matrix
            band8 = nan(36,2);
            for jj=1:36
                rowidx = find(strcmp(momentlabels,sprintf('%s(j=%i)',d8label{kk},jj)));
                x = sort(momentDraws(rowidx,~isnan(momentDraws(rowidx,:))));
                m = numel(x);
                if m==0, continue, end
                pos = 100*((0.5:1:m-0.5)/m);
                for pp=1:2
                    pv = 2.5+95*(pp-1);
                    if m==1 || pv<=pos(1)
                        band8(jj,pp) = x(1);
                    elseif pv>=pos(end)
                        band8(jj,pp) = x(m);
                    else
                        band8(jj,pp) = interp1(pos,x,pv,'linear');
                    end
                end
            end
            subplot(3,2,(rr-1)*3+kk)
            plot(expRange,d8data{kk},'k--','LineWidth',2)
            hold on
            plot(expRange,band8,'k:','LineWidth',0.5,'HandleVisibility','off')
            legtext = {'Data'};
            if hasFit(rr)
                plot(expRange,Fit{rr}.(m8field{kk}),'r-','LineWidth',1.5)
                legtext = [legtext,{'Match means and variances'}]; %#ok<AGROW>
            end
            if hasFit(rr+2)
                plot(expRange,Fit{rr+2}.(m8field{kk}),'g-.','LineWidth',1.5)
                legtext = [legtext,{'Match covariances too'}]; %#ok<AGROW>
            end
            hold off
            xlim([0 40]); grid on; box on
            xlabel('Experience')
            title(['(',panelletters((rr-1)*3+kk),') ',m8title{kk}],'Interpreter','latex')
            if kk==1 && ~isempty(legtext) % one legend per row, on its first panel, as in Kaplan's figure
                legend(legtext,'Location','northeast','FontSize',8)
            end
        end
    end
    saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig8.png');
end

% --- Figure 9: wealth distribution ---------------------------------------------------------------
if hasFit(1) || hasFit(2)
    load('./SavedOutput/Kaplan2012_TargetMoments_PSID.mat','TargetMoments_PSID')
    w9data  = {TargetMoments_PSID.CustomModelStats.Assets_fraczeroneg(1:36), ...
               TargetMoments_PSID.AgeConditionalStats.Assets.Variance(1:36), ...
               TargetMoments_PSID.CustomModelStats.Assets_wage_cov(1:36), ...
               TargetMoments_PSID.CustomModelStats.Assets_hoursworked_cov(1:36), ...
               TargetMoments_PSID.AgeConditionalStats.Assets.Gini(1:36)};
    w9label = {'CMS.Assets_fraczeroneg','ACS.Assets.Variance','CMS.Assets_wage_cov','CMS.Assets_hoursworked_cov','ACS.Assets.Gini'};
    w9field = {'fraczeroneg','varlogassets','covassetswage','covassetshours','giniassets'};
    w9title = {'(a) Fraction with negative or zero assets','(b) Variance log wealth for wealth > 0', ...
               '(c) Covariance log wealth, log wages','(d) Covariance log wealth, log hours','(e) Gini coefficient for wealth'};
    figure(9); clf
    set(gcf,'Position',[100 100 900 1100]);
    for kk=1:5
        % bootstrap band for this profile: rows labelled <label>(j=1)..(j=36) of the full draw matrix
        band9 = nan(36,2);
        for jj=1:36
            rowidx = find(strcmp(momentlabels,sprintf('%s(j=%i)',w9label{kk},jj)));
            x = sort(momentDraws(rowidx,~isnan(momentDraws(rowidx,:))));
            m = numel(x);
            if m==0, continue, end
            pos = 100*((0.5:1:m-0.5)/m);
            for pp=1:2
                pv = 2.5+95*(pp-1);
                if m==1 || pv<=pos(1)
                    band9(jj,pp) = x(1);
                elseif pv>=pos(end)
                    band9(jj,pp) = x(m);
                else
                    band9(jj,pp) = interp1(pos,x,pv,'linear');
                end
            end
        end
        subplot(3,2,kk)
        plot(expRange,w9data{kk},'k--','LineWidth',2)
        hold on
        plot(expRange,band9,'k:','LineWidth',0.5,'HandleVisibility','off')
        legtext = {'Data'};
        if hasFit(1)
            plot(expRange,Fit{1}.(w9field{kk}),'r-.','LineWidth',1.5)
            legtext = [legtext,{'With unemployment: estimate \chi'}]; %#ok<AGROW>
        end
        if hasFit(2)
            plot(expRange,Fit{2}.(w9field{kk}),'c--','LineWidth',1.5)
            legtext = [legtext,{'With unemployment: lazy types'}]; %#ok<AGROW>
        end
        hold off
        xlim([0 40]); grid on
        xlabel('Experience')
        title(w9title{kk})
        if kk==1 % one legend, on the first panel, as in Kaplan's figure (a legend per panel crowds the 3x2 grid)
            legend(legtext,'Location','northeast','FontSize',8)
        end
    end
    saveas(gcf,'./SavedOutput/Graphs/Kaplan2012_Fig9.png');
end

fprintf('Kaplan2012_FiguresTable2: wrote Figures 5-7%s to SavedOutput/Graphs/\n',repmat(' and 8-9',1,any(hasFit)))
