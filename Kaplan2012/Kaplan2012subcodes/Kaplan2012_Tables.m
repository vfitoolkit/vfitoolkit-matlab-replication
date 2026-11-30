% Kaplan2012_Tables
%
% Writes the replications of Kaplan (2012) Tables 1 and 2 to ./SavedOutput/LatexInputs/Kaplan2012_Table1.tex
% and Kaplan2012_Table2.tex, from the saved estimation results. Layout follows his tables (one column per
% estimation; rows: estimated parameters with confidence intervals below, the overidentification test, and
% the targeted moments). Only our numbers appear: the write-up shows his original table above each one.
%   Table 1: (1) means only, (2) means only with the borrowing limit fixed at zero, (3) means and variances
%   Table 2: time-endowment-shock model; (1) chi estimated and (2) lazy types, means and variances;
%            (3) and (4) the same variants with the covariances added
% beta and E[phi^pow] are estimated jointly here (Kaplan calibrates them by nested root-finds), so they are
% reported among the estimated parameters. sigma^2_y has no row: it touches no targeted moment (see the
% write-up's deviations list). The borrowing limit is reported in average-annualized-wage units, as in his
% tables. The J-statistic uses the diagonal bootstrap weights of the estimation (Kaplan fn 22) without the
% x100 factor on the p75-wealth cell; p-value via gammainc (no Statistics Toolbox): 1-chi2cdf(J,k)=1-gammainc(J/2,k/2).
%
% Also writes Kaplan's Table 3 (observations lost at each stage of the sample selection) from the counts saved
% by the PSID and CEX data builds.
%
% Reads  ./SavedOutput/Kaplan2012_Estimation_Table1col1_startKaplan.mat, _Table1col2.mat, _Table1col3.mat,
%        _Table2col1.mat ... _Table2col4.mat, ./SavedOutput/Kaplan2012_BootstrapMoments.mat,
%        ./SavedOutput/Kaplan2012_Table3counts_PSID.mat, _Table3counts_CEX.mat, and
%        Params.avgannualizedwage from the workspace (set in Kaplan2012.m)
% Writes ./SavedOutput/LatexInputs/Kaplan2012_Table1.tex, Kaplan2012_Table2.tex, Kaplan2012_Table3.tex, and
%        Kaplan2012_Table5.tex / Table6.tex once the cohort-effects estimations have run

aw_tab=Params.avgannualizedwage;
load('./SavedOutput/Kaplan2012_BootstrapMoments.mat','CoVarMatrixDataMomentsEstim')

T1c1=load('./SavedOutput/Kaplan2012_Estimation_Table1col1_startKaplan.mat');
T1c2=load('./SavedOutput/Kaplan2012_Estimation_Table1col2.mat');
T1c3=load('./SavedOutput/Kaplan2012_Estimation_Table1col3.mat');
T2c1=load('./SavedOutput/Kaplan2012_Estimation_Table2col1.mat');
T2c2=load('./SavedOutput/Kaplan2012_Estimation_Table2col2.mat');
T2c3=load('./SavedOutput/Kaplan2012_Estimation_Table2col3.mat');
T2c4=load('./SavedOutput/Kaplan2012_Estimation_Table2col4.mat');

% One entry per column: estimates, confidence intervals, J-statistic, degrees of freedom, p-value
tabEP={{T1c1.EstimParams_sK,T1c2.EstimParams_col2,T1c3.EstimParams_col3}, ...
       {T2c1.EstimParams_t2c1,T2c2.EstimParams_t2c2,T2c3.EstimParams_t2c3,T2c4.EstimParams_t2c4}};
tabCI={{T1c1.EstimParamsConfInts_sK,T1c2.EstimParamsConfInts_col2,T1c3.EstimParamsConfInts_col3}, ...
       {T2c1.EstimParamsConfInts_t2c1,T2c2.EstimParamsConfInts_t2c2,T2c3.EstimParamsConfInts_t2c3,T2c4.EstimParamsConfInts_t2c4}};
tabES={{T1c1.estsummary_sK,T1c2.estsummary_col2,T1c3.estsummary_col3}, ...
       {T2c1.estsummary_t2c1,T2c2.estsummary_t2c2,T2c3.estsummary_t2c3,T2c4.estsummary_t2c4}};
tabNP={[numel(T1c1.EstimParamNames),numel(T1c2.EstimParamNames_col2),numel(T1c3.EstimParamNames_col3)], ...
       [numel(T2c1.EstimParamNames_t2c1),numel(T2c2.EstimParamNames_t2c2),numel(T2c3.EstimParamNames_t2c3),numel(T2c4.EstimParamNames_t2c4)]};

% Rows: field name, label, number format
rowfield={'gamma','sigma','CVphipow','alowerbar','sig2h','sig2c','chi','corr_hbar_phi','beta','Ephipow'};
rowlabel={'$\gamma$','$\sigma$','$CV[\varphi]$','$\underline{a}$','$\sigma^2_{\varepsilon,h}$','$\sigma^2_{\varepsilon,c}$','$\chi$','$\rho_{\varphi,\bar{\pi}}$','$\beta$','$E[\varphi^{pow}]$'};
rowfmt={'%.2f','%.2f','%.2f','%.2f','%.3f','%.3f','%.2f','%.2f','%.4f','%.2f'};

% Targeted moments (X marks), one row per moment block and one column per estimation
momlabel={'$E[\log c]$ (slope)','$E[\log h]$','$p75$ wealth','$V[\log c]$','$V[\log h]$','$COV[\log w,\log h]$','$COV[\log c,\log h]$','$COV[\log w,\log c]$'};
tabMom={[1,1,1; 1,1,1; 1,1,1; 0,0,1; 0,0,1; 0,0,0; 0,0,0; 0,0,0], ...
        [1,1,1,1; 1,1,1,1; 1,1,1,1; 1,1,1,1; 1,1,1,1; 0,0,1,1; 0,0,1,1; 0,0,1,1]};

tabfile={'./SavedOutput/LatexInputs/Kaplan2012_Table1.tex','./SavedOutput/LatexInputs/Kaplan2012_Table2.tex'};
tabCoVar={CoVarMatrixDataMomentsEstim,CoVarMatrixDataMomentsEstim};
% Footnote marker: the column whose rho estimate carries the note (0 = none), and the note itself ('' = none)
tabRhoMark={0,0};
tabNote={'',''};

% Kaplan's Tables 5 and 6 (Appendix I): Tables 1 and 2 re-estimated with cohort effects (driver
% cohorteffects=1, Kaplan2012_Estimation_Table5colX.mat / Table6colX.mat). Same columns, rows and targeted
% moments; the J-statistics use the cohort-effects bootstrap covariance. Each is written once all its column
% files exist (the two tables come from separate server jobs). Column 1 of Table 5 is the better of part 3's
% two starts (see below).
if exist('./SavedOutput/Kaplan2012_Estimation_Table5col1.mat','file')==2 && exist('./SavedOutput/Kaplan2012_Estimation_Table5col2.mat','file')==2 && exist('./SavedOutput/Kaplan2012_Estimation_Table5col3.mat','file')==2
    T5c1=load('./SavedOutput/Kaplan2012_Estimation_Table5col1.mat');
    T5c2=load('./SavedOutput/Kaplan2012_Estimation_Table5col2.mat');
    T5c3=load('./SavedOutput/Kaplan2012_Estimation_Table5col3.mat');
    % Column 1: the better (lower weighted objective) of the run from our Table 1 champion and the run from
    % Kaplan's Table 5 point (part 3's probe), as Table 1 column 1 is
    EP5c1=T5c1.EstimParams; CI5c1=T5c1.EstimParamsConfInts; ES5c1=T5c1.estsummary;
    if exist('./SavedOutput/Kaplan2012_Estimation_Table5col1_startKaplan.mat','file')==2
        T5c1sK=load('./SavedOutput/Kaplan2012_Estimation_Table5col1_startKaplan.mat');
        fprintf('Kaplan2012_Tables: Table 5 column 1 objective, our start %.2f, Kaplan start %.2f \n',T5c1.estsummary.objectivefnval,T5c1sK.estsummary_sK.objectivefnval)
        if T5c1sK.estsummary_sK.objectivefnval<T5c1.estsummary.objectivefnval
            EP5c1=T5c1sK.EstimParams_sK; CI5c1=T5c1sK.EstimParamsConfInts_sK; ES5c1=T5c1sK.estsummary_sK;
        end
    end
    tabEP{end+1}={EP5c1,T5c2.EstimParams_col2,T5c3.EstimParams_col3};
    tabCI{end+1}={CI5c1,T5c2.EstimParamsConfInts_col2,T5c3.EstimParamsConfInts_col3};
    tabES{end+1}={ES5c1,T5c2.estsummary_col2,T5c3.estsummary_col3};
    tabNP{end+1}=[numel(T5c1.EstimParamNames),numel(T5c2.EstimParamNames_col2),numel(T5c3.EstimParamNames_col3)];
    tabMom{end+1}=tabMom{1};
    tabfile{end+1}='./SavedOutput/LatexInputs/Kaplan2012_Table5.tex';
    tabRhoMark{end+1}=0;
    tabNote{end+1}='';
    CoVarCohort_tab=load('./SavedOutput/Kaplan2012_BootstrapMoments_cohort.mat','CoVarMatrixDataMomentsEstim');
    tabCoVar{end+1}=CoVarCohort_tab.CoVarMatrixDataMomentsEstim;
end
if exist('./SavedOutput/Kaplan2012_Estimation_Table6col1.mat','file')==2 && exist('./SavedOutput/Kaplan2012_Estimation_Table6col2.mat','file')==2 && exist('./SavedOutput/Kaplan2012_Estimation_Table6col3.mat','file')==2 && exist('./SavedOutput/Kaplan2012_Estimation_Table6col4.mat','file')==2
    T6c1=load('./SavedOutput/Kaplan2012_Estimation_Table6col1.mat');
    T6c2=load('./SavedOutput/Kaplan2012_Estimation_Table6col2.mat');
    T6c3=load('./SavedOutput/Kaplan2012_Estimation_Table6col3.mat');
    % Column 4 reports the estimation with rho=corr_hbar_phi restricted to [0,2] (Kaplan's box is [-1,2]); the
    % unrestricted column-4 estimate (rho=-0.60) is discussed in the write-up text. Same parameters, so the same d.f.
    T6c4=load('./SavedOutput/Kaplan2012_Estimation_Table6col4_rhononneg.mat');
    tabEP{end+1}={T6c1.EstimParams_t2c1,T6c2.EstimParams_t2c2,T6c3.EstimParams_t2c3,T6c4.EstimParams_t2c4_rho0};
    tabCI{end+1}={T6c1.EstimParamsConfInts_t2c1,T6c2.EstimParamsConfInts_t2c2,T6c3.EstimParamsConfInts_t2c3,T6c4.EstimParamsConfInts_t2c4_rho0};
    tabES{end+1}={T6c1.estsummary_t2c1,T6c2.estsummary_t2c2,T6c3.estsummary_t2c3,T6c4.estsummary_t2c4_rho0};
    tabNP{end+1}=[numel(T6c1.EstimParamNames_t2c1),numel(T6c2.EstimParamNames_t2c2),numel(T6c3.EstimParamNames_t2c3),numel(T6c4.EstimParamNames_t2c4)];
    tabMom{end+1}=tabMom{2};
    tabfile{end+1}='./SavedOutput/LatexInputs/Kaplan2012_Table6.tex';
    tabRhoMark{end+1}=4;
    tabNote{end+1}='$^{a}$ Estimated subject to $\rho_{\varphi,\bar{\pi}}\geq 0$.';
    CoVarCohort_tab=load('./SavedOutput/Kaplan2012_BootstrapMoments_cohort.mat','CoVarMatrixDataMomentsEstim');
    tabCoVar{end+1}=CoVarCohort_tab.CoVarMatrixDataMomentsEstim;
end

for tt=1:numel(tabfile)
    ncol=numel(tabEP{tt});
    % J-statistic of each column (diagonal bootstrap weights, as in the estimation)
    Jtab=zeros(1,ncol); dftab=zeros(1,ncol); ptab=zeros(1,ncol);
    for cc=1:ncol
        mvec_tab=tabES{tt}{cc}.currentmomentvec(:);
        tvec_tab=tabES{tt}{cc}.targetmomentvec(:);
        sd_tab=sqrt(diag(tabCoVar{tt}(1:numel(mvec_tab),1:numel(mvec_tab))));
        Jtab(cc)=sum(((mvec_tab-tvec_tab)./sd_tab).^2);
        dftab(cc)=numel(mvec_tab)-tabNP{tt}(cc);
        ptab(cc)=1-gammainc(Jtab(cc)/2,dftab(cc)/2);
    end

    FID=fopen(tabfile{tt},'w');
    fprintf(FID,'%% Auto-generated by Kaplan2012_Tables.m -- do not edit by hand \n');
    fprintf(FID,['\\begin{tabular}{l',repmat('c',1,ncol),'} \\hline\\hline \n']);
    for cc=1:ncol
        fprintf(FID,' & (%i)',cc);
    end
    fprintf(FID,' \\\\ \\hline \n');
    fprintf(FID,['\\multicolumn{',num2str(ncol+1),'}{l}{\\textit{Estimated parameters}} \\\\ \n']);
    for rr=1:numel(rowfield)
        inany=0;
        for cc=1:ncol
            if isfield(tabEP{tt}{cc},rowfield{rr})
                inany=1;
            end
        end
        if inany==0 && ~strcmp(rowfield{rr},'alowerbar')
            continue % row not estimated in any column of this table
        end
        % estimate line
        fprintf(FID,'%s',rowlabel{rr});
        for cc=1:ncol
            if isfield(tabEP{tt}{cc},rowfield{rr})
                v=tabEP{tt}{cc}.(rowfield{rr});
                if strcmp(rowfield{rr},'alowerbar'), v=v/aw_tab; end
                fprintf(FID,[' & ',rowfmt{rr}],v);
                if strcmp(rowfield{rr},'corr_hbar_phi') && cc==tabRhoMark{tt}
                    fprintf(FID,'$^{a}$');
                end
            elseif strcmp(rowfield{rr},'alowerbar')
                fprintf(FID,' & 0 (fixed)');
            else
                fprintf(FID,' & ');
            end
        end
        fprintf(FID,' \\\\ \n');
        % confidence-interval line
        for cc=1:ncol
            if isfield(tabEP{tt}{cc},rowfield{rr})
                ci=tabCI{tt}{cc}.(rowfield{rr});
                if strcmp(rowfield{rr},'alowerbar'), ci=ci/aw_tab; end
                fprintf(FID,[' & (',rowfmt{rr},', ',rowfmt{rr},')'],ci(1),ci(2));
            else
                fprintf(FID,' & ');
            end
        end
        fprintf(FID,' \\\\ \n');
    end
    fprintf(FID,['\\multicolumn{',num2str(ncol+1),'}{l}{\\textit{Test of overidentifying restrictions}} \\\\ \n']);
    fprintf(FID,'$J$-statistic (d.f.)');
    for cc=1:ncol
        fprintf(FID,' & %.1f (%i)',Jtab(cc),dftab(cc));
    end
    fprintf(FID,' \\\\ \n');
    fprintf(FID,'$p$-value');
    for cc=1:ncol
        fprintf(FID,' & %.2f',ptab(cc));
    end
    fprintf(FID,' \\\\ \n');
    fprintf(FID,['\\multicolumn{',num2str(ncol+1),'}{l}{\\textit{Targeted moments}} \\\\ \n']);
    for mm=1:numel(momlabel)
        if any(tabMom{tt}(mm,:))
            fprintf(FID,'%s',momlabel{mm});
            for cc=1:ncol
                if tabMom{tt}(mm,cc)==1
                    fprintf(FID,' & X');
                else
                    fprintf(FID,' & ');
                end
            end
            fprintf(FID,' \\\\ \n');
        end
    end
    fprintf(FID,'\\hline\\hline \n');
    if ~isempty(tabNote{tt})
        fprintf(FID,['\\multicolumn{',num2str(ncol+1),'}{l}{\\footnotesize ']);
        fprintf(FID,'%s',tabNote{tt});
        fprintf(FID,'} \\\\ \n');
    end
    fprintf(FID,'\\end{tabular} \n');
    fclose(FID);
    fprintf('Kaplan2012_Tables: wrote %s (J: %s; p: %s) \n',tabfile{tt},mat2str(Jtab,4),mat2str(ptab,2))
end

%% Table 3: observations lost at each stage of the sample selection
% PSID counts (Kaplan2012_EmpiricalMoments_PSID): element 1 is the full extract, then the count remaining
% after each restriction in order -- 2 SRC, 3 heads, 4 males, 5 education, 6 1968-69 waves, 7 age,
% 8 experience, 9 one primary earner, 10 hours, 11 minimum wage, 12 earnings. CEX counts
% (Kaplan2012_CEXConsumptionPanel and Kaplan2012_EmpiricalMoments_CEX) are interviews down to the CUs with
% four interviews, then CU-years; our CEX steps run in a different order from Kaplan's (age and hours before
% the earner screens, male head/education/experience last), so the CEX column has three extra rows and each
% row is the loss at our step for that criterion. Rows follow Kaplan's table.
load('./SavedOutput/Kaplan2012_Table3counts_PSID.mat','Table3_PSIDobservations','Table3_PSIDuniqueHHs')
load('./SavedOutput/Kaplan2012_Table3counts_CEX.mat','counts_cex')
PO=Table3_PSIDobservations; PU=Table3_PSIDuniqueHHs; CC=counts_cex;
% columns: PSID observations, PSID unique households, CEX observations; NaN = blank; first and last rows are
% levels, the rest losses (printed in parentheses)
t3label={'PSID SRC, 1968--2005','CEX, 1980--2003','Heads of households','Males','Less than 4 interviews', ...
         'Missing years ed','PSID 68, 69 waves','Age','Experience','One primary earner', ...
         'Only 5th quarterly interview','Hours','Min wage','Earnings $>$ 1M', ...
         'Survey year outside 1980--2003','Incomplete income reporters','Other missing data','Final sample'};
t3val=[PO(2), PU(2), NaN; ...
       NaN, NaN, CC.nInterviews; ...
       PO(2)-PO(3), PU(2)-PU(3), NaN; ...
       PO(3)-PO(4), PU(3)-PU(4), CC.nAfterSurveyYears-CC.nAfterMale; ...
       NaN, NaN, CC.nInterviews-4*CC.nCUsFourInterviews; ...
       PO(4)-PO(5), PU(4)-PU(5), CC.nAfterMale-CC.nAfterEducation; ...
       PO(5)-PO(6), PU(5)-PU(6), NaN; ...
       PO(6)-PO(7), PU(6)-PU(7), CC.nAfterYear-CC.nAfterAge; ...
       PO(7)-PO(8), PU(7)-PU(8), CC.nAfterEducation-CC.nAfterExperience; ...
       PO(8)-PO(9), PU(8)-PU(9), CC.nDropOnePrimaryEarner; ...
       NaN, NaN, 3*CC.nCUsFourInterviews; ...
       PO(9)-PO(10), PU(9)-PU(10), CC.nAfterAge-CC.nAfterHours; ...
       PO(10)-PO(11), PU(10)-PU(11), CC.nDropMinWage; ...
       PO(11)-PO(12), PU(11)-PU(12), NaN; ...
       NaN, NaN, (CC.nCUsFourInterviews-CC.nAfterYear)+(CC.nPanel-CC.nAfterSurveyYears); ...
       NaN, NaN, CC.nDropIncompleteReporter; ...
       NaN, NaN, CC.nAfterExperience-CC.nFinal; ...
       PO(12), PU(12), CC.nFinal];
% Check: each column's losses add up from its first level to its final level
t3psidsum=t3val(1,1)-sum(t3val(3:end-1,1),'omitnan');
t3cexsum=t3val(2,3)-sum(t3val(3:end-1,3),'omitnan');
fprintf('Kaplan2012_Tables: Table 3 accounting, PSID %d vs final %d, CEX %d vs final %d (should agree)\n',t3psidsum,t3val(end,1),t3cexsum,t3val(end,3))
FID=fopen('./SavedOutput/LatexInputs/Kaplan2012_Table3.tex','w');
fprintf(FID,'%% Auto-generated by Kaplan2012_Tables.m -- do not edit by hand \n');
fprintf(FID,'\\begin{tabular}{lccc} \\hline\\hline \n');
fprintf(FID,' & PSID & PSID & CEX \\\\ \n');
fprintf(FID,' & Observations & Unique households & Observations \\\\ \\hline \n');
for rr=1:numel(t3label)
    fprintf(FID,'%s',t3label{rr});
    for cc=1:3
        v=t3val(rr,cc);
        if isnan(v)
            fprintf(FID,' & ');
        else
            vstr=regexprep(sprintf('%d',round(v)),'(\d)(?=(\d{3})+$)','$1{,}');
            if rr==1 || rr==2 || rr==numel(t3label)
                fprintf(FID,' & %s',vstr);
            else
                fprintf(FID,' & (%s)',vstr);
            end
        end
    end
    if rr==numel(t3label)-1
        fprintf(FID,' \\\\ \\hline \n');
    else
        fprintf(FID,' \\\\ \n');
    end
end
fprintf(FID,'\\hline\\hline \n');
fprintf(FID,'\\end{tabular} \n');
fclose(FID);
fprintf('Kaplan2012_Tables: wrote ./SavedOutput/LatexInputs/Kaplan2012_Table3.tex \n')

%% Table 4: wage process parameter estimates (Appendix E)
% From Kaplan2012_WageProcess: columns (1) year effects and (2) cohort effects in the first stage, with an
% experience quartic in the transitory variance; (3)-(4) the same with time effects in the shock variances.
load('./SavedOutput/Kaplan2012_WageProcess.mat','WageProcess')
t4label={'$\rho$','$\upsilon_\alpha$','$\upsilon_\eta$','$\upsilon_\varepsilon$'};
FID=fopen('./SavedOutput/LatexInputs/Kaplan2012_Table4.tex','w');
fprintf(FID,'%% Auto-generated by Kaplan2012_Tables.m -- do not edit by hand \n');
fprintf(FID,'\\begin{tabular}{lcccc} \\hline\\hline \n');
fprintf(FID,' & & & \\multicolumn{2}{c}{Time effects in $(\\upsilon_\\eta,\\upsilon_\\varepsilon)$} \\\\ \n');
fprintf(FID,' & Year effects & Cohort effects & Year effects & Cohort effects \\\\ \\hline \n');
fprintf(FID,'\\multicolumn{5}{l}{\\textit{Estimated parameters}} \\\\ \n');
for rr=1:4
    fprintf(FID,'%s',t4label{rr});
    for cc=1:4
        fprintf(FID,' & %.3f',WageProcess.(sprintf('spec%i',cc)).estimates(rr));
    end
    fprintf(FID,' \\\\ \n');
    for cc=1:4
        fprintf(FID,' & (%.3f, %.3f)',WageProcess.(sprintf('spec%i',cc)).ci90(1,rr),WageProcess.(sprintf('spec%i',cc)).ci90(2,rr));
    end
    fprintf(FID,' \\\\ \n');
end
fprintf(FID,'\\hline\\hline \n');
fprintf(FID,'\\end{tabular} \n');
fclose(FID);
fprintf('Kaplan2012_Tables: wrote ./SavedOutput/LatexInputs/Kaplan2012_Table4.tex \n')
