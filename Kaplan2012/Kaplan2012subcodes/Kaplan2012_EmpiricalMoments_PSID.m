% Kaplan2012_EmpiricalMoments_PSID
%
% Builds the PSID-sourced empirical moments used in the Kaplan (2012)
% GMM estimation. Reads PSID raw data, imposes the Appendix-A sample
% restrictions, then computes the regression-residual moments on
% earnings, hours and wages, and the wealth-supplement moments.
%
% Expects in the workspace:
%   fulldataload  (1x3 vector; element 1: 2 = rebuild from the raw PSID
%                 extract, <=1 = load the cached restricted sample and
%                 rebuild only the regressions/moments)
%
% Produces in the workspace:
%   TargetMoments_PSID  struct of moments, ready to be merged into the
%                       global TargetMoments
%
% Side files written:
%   ./Data/PSIDrawdata.mat
%   ./Data/PSIDdata_unrestrictedsample.mat
%   ./Data/PSIDdata_restrictedsample.mat

%% Definition of life-cycle:
% Kaplan (2012), pg 478: I use potential labor market experience, defined
% as age minus years of education muins 6, as a measure of the life-cycle
% and focus on the range of potential experience from 3 to 38. All major
% features of the data are unaffected by using age, rather than experience,
% as the life-cycle variable.

%% Variable definitions (pg 477 of Kaplan 2012)

% Hours: defined as total annual hours of work, constructed as actual weeks
% worked multiplied by usual hours worked per week

% Labor market earnings: defined as wage and salary income from all jobs,
% including bonuses, tips, and overtime plus the labor part of income from
% self-employment.

% Wages: constructed as earnings divided by annual hours

%% Construction of moments
% Kaplan (2012), pg 478: The focus of the paper is on residual inequality:
% cross-sectional variation in consumption an labor supply that is not
% accounted for by fixed individual differences in observed
% characteristics. To extract the residual component of each variable, I
% run a first-stage regression on a full set of experience dummies, four
% education dummies interacted with either year or cohort dummies (see
% below) and race dummies. Mean life-cycle profiles are constructed as the
% estimated coefficients on the experience dummies in this regression.
% Second moments are constructed using the residuals from this regression.
% All confidence intervals are calculated by bootstrap.
% Extra: Paper reports results using year dummmies, the analysis is
% repeated instead using cohort dummies with results in Appendix I.


%% PSID data import
% Calendar years that correspond to each column of the panel matrices (used by
% the wealth/weight extractions and the minimum-wage screen)
PSIDsampleyears=[1968:1:1997,1999,2001,2003,2005];
% fulldataload(1): 2 = import the raw extract and build the panel (memory-heavy:
% ~64-128GB), then impose the sample restrictions; 1 = impose the sample
% restrictions on the cached pre-restriction panel (PSIDdata_unrestrictedsample.mat);
% 0 = load the cached restricted panel. Modes 2 and 1 also save the sample-
% selection counts (Kaplan's Table 3) and need FRED (minimum wage).
if fulldataload(1)==2
    % Kaplan (2012), Appendix A: Use the data from the 1970-2005 waves (annual 1968-1997, bi-annual 1997-on).
    % Questions about labor income and work hours refer to the previous year.
    % Thus the 1970-1997 waves contain data on earings in 1969-1996, and the
    % 1999-2005 waves contain bi-annual data on earnings from 1998-2004. I do
    % not use the 1968 or 1969 waves because data on weeks spent unemployed
    % only became available in the 1970 wave.
    %    The PSID data are released in two stages: an early release file with
    % variables named ERxxxxx, and a final release file with variables named
    % Vxxxx. The final release file contains data that have been subject to
    % more stringent cleaning and checking processes and contains a number of
    % constructed variables (e.g., total annual labor income of the head and
    % spouse). From 1994 on, the final release files have not been made
    % available. Instead, clean variables for labor income, annual hours, and
    % several other variables are available in the Family Income-Plus Files and
    % Hours of Work and Wages Files. I restrict attention to the core Survey
    % Research Center (SRC) subsample. This selection is imposed by retaining
    % only those households with identifiers of 3000 or below.
    %    Top coding: I deal with top-coded observations by assuming that the
    % underlying distribution for each component of income is Pareto, and by
    % forecasting the mean value of the top-coded observations by extrapolating
    % a Pareto density fitted to the non-top-coded end of the observed
    % distribuion.
    %    Variable definitions: Annual earnings of the household head include
    % all income from wages, salaries, commisions, bonuses, overtime and the
    % labor part of self-employment income. The PSID spilts self-employment
    % income into asset and labor components using a 50-50 rule. Annual hours
    % of work are defined as the sum of annual hours worked on the main job and
    % on extra jobs plus annual hours of overtime. It is computed by the PSID
    % using information on usual hours worked per week and the number of actual
    % hours worked in the last year. Hourly wages are constructed as annual
    % earnings divided by annual hours. Weeks unemployed are defined as the
    % number of weeks of work that were missed due to unemployment or temporary
    % layoff.
    %    Wealth data: The most reliable source for data on wealth inequality is
    % the Survey of Consumer Finances (SCF). However, to avoid the use of a
    % fourth data source and to maintain a sample that is consistent with the
    % one used for data on consumption, hours and wages, I use wealth data from
    % a supplemental questionnaire in the PSID that was administered to a
    % subsample of the panel in 1984, 1989, 1994, 1999, 2001, 2003, and 2005.
    % Moreover, the use of PSID allows for the inclusion of evidence on the
    % covariance of wealth with wages and hours over the life cycle, for which
    % the model provides strong predictions. I define wealth as total net
    % wealth of a household. Although the model features only a single
    % risk-free asset with which households can save, the use of total wealth,
    % which includes elements such as housing and other nonliquid assets, is
    % justified on two grounds. First, it is likely that almost all assets held
    % by households can be liquidated within a year. Since the model period is
    % annual, this is consistent with including seemingly nonliquid assets in
    % the definition of wealth. Second, running down assets to smooth the
    % effects of wage shocks in the model can be though of in terms of
    % borrowing against collaterizable assets in the real world.
    %    Selection criteria: A household is retained in the sample in every
    % year that it satisfies all of the selection criteria. Thus households may
    % drop in and out of the sample. The following selection criteria are
    % imposed: (i) retain only SRC sample; (ii) keep only heads of households;
    % (iii) keep only males; (iv) drop observations with missing data on years
    % of education; (v) drop 1968 and 1969 wages; (vi) keep only individuals
    % aged between 20 and 60; (vii) keep only individuals with between 3 and 38
    % years of potential labor market experience; (vii) drop households with a
    % second earner who earned at least half the amount earned by the male
    % head---this is the single primary earner assumption discussed in the main
    % text; (ix) keep only individuals who worked between 520 and 5200 hours
    % during the calendar year; (x) drop observations where the nominal wage is
    % less than half the corresponding minimum wage for that year; (xi) drop 13
    % observations with earings greater than $1,000,000. The final sample
    % contains 46,369 individual/year observations and 5469 distinct
    % individuals. Table 3 shows the number of observations and individuals
    % lost at each stage of the selection process.

    % J367082 = the J363542 extract (864 variables, identical values in all 85,536 rows -- checked
    % 2026-11-06) plus the 184 head weeks-unemployed variables of Data/PSID/WeeksUnemployed_VariableList.txt
    PSIDrawdata=ImportPSIDdata('./Data/PSID/J367082',struct('datatype','rawdata'));
    % The raw import as a .mat is ~32GB (and nothing downstream reads it), so it is only written when asked
    % for: set savePSIDrawdata=1 in Kaplan2012.m
    if ~exist('savePSIDrawdata','var')
        savePSIDrawdata=0;
    end
    if savePSIDrawdata==1
        save('./Data/PSIDrawdata.mat','PSIDrawdata','-v7.3');
    end

    IncomeVarNames={'V74','V514','V1196','V1897','V2498','V3051','V3463','V3863','V5031','V5627','V6174','V6767','V7413','V8066','V8690','V9376','V11023','V12372','V13624','V14671','V16145','V17534','V18878','V20178','V21484','V23323','ER4140','ER6980','ER9231','ER12080','ER16463','ER20443','ER24116','ER27931'}; % [07]ER40921 [09]ER46829 [11]ER52237 [13]ER58038 [15]ER65216 [17]ER71293 [19]ER77315
    PSIDpanel.income=PSIDpanelmatrixfromVarNames(PSIDrawdata,IncomeVarNames);

    SpouseIncomeVarNames={'V75','V516','V1198','V1899','V2500','V3053','V3465','V3865','V4379','V5289','V5788','V6398','V6988','V7580','V8273','V8881','V10263','V11404','V12803','V13905','V14920','V16420','V17836','V19136','V20436','V23324','ER4144','ER6984','ER9235','ER12082','ER16465','ER20447','ER24135','ER27943'}; % [07]ER40933 [09]ER46841 [11]ER52249 [13]ER58050 [15]ER65244 [17]ER71321 [19]ER77343
    % Note: PSID calls it Wife Labor Income until 93, and then Spouse labor
    % income after that. Up until 1993 it includes farm and (labor-part of)
    % business income, from 1994 on it does not. Since it is only used for
    % sample restriction I am just using it as is.
    PSIDpanel.spouseincome=PSIDpanelmatrixfromVarNames(PSIDrawdata,SpouseIncomeVarNames);

    HoursWorkedVarNames={'V47','V465','V1138','V1839','V2439','V3027','V3423','V3823','V4332','V5232','V5731','V6336','V6934','V7530','V8228','V8830','V10037','V11146','V12545','V13745','V14835','V16335','V17744','V19044','V20344','V21634','ER4096','ER6936','ER9187','ER12174','ER16471','ER20399','ER24080','ER27886'}; % [07]ER40876 [09]ER46767 [11]ER52175 [13]ER57976 [15]ER65156 [17]ER71233 [19]ER77255
    PSIDpanel.hoursworked=PSIDpanelmatrixfromVarNames(PSIDrawdata,HoursWorkedVarNames);

    % Weeks unemployed of the head in the previous calendar year (Kaplan's Figure 8: the extensive margin
    % hbar=(52-weeks unemployed)/52, and usual weekly hours = annual hours/(52-weeks unemployed)). Kaplan
    % Appendix A: "Weeks unemployed are defined as the number of weeks of work that were missed due to
    % unemployment or temporary layoff"; the variable starts in the 1970 wave. The PSID question changes
    % over the waves (variable IDs from the PSID cross-year index, Data/PSID/WeeksUnemployed_VariableList.txt):
    %   1970-1975: weeks of work missed because unemployed or on strike (strikes cannot be separated out),
    %              asked separately of heads working now and of heads not working now
    %   1976-1993: weeks of work missed because unemployed or temporarily laid off, asked separately of heads
    %              working now, not working now but worked since the prior year, and (from 1985) last worked
    %              before the prior year
    %   1994-2001: the same, but the first two branches report days, weeks or months (one of the three)
    %   2003-2005: unemployment (BC8, time spent unemployed and looking) and temporary layoff (BC14, work
    %              missed) asked separately, each in days, weeks or months; the two are added
    % Conversions to weeks: days of work missed /5 (working days), BC8's days of time unemployed /7
    % (calendar days), months *52/12. Coding: 0 = inapplicable or none (contributes 0 weeks), weeks 1 = "one
    % week or less"; DK/NA codes (weeks/months >=98, days >=998, and whether-questions 8 or 9) give NaN.
    % One column per wave, aligned with PSIDsampleyears below; '' = not asked that wave.
    WUcols=[1968:1:1997,1999,2001,2003,2005];
    WUweeks1=[{'',''},{'V1291','V1997','V2595','V3128','V3543','V3996'},{'V4505','V5414','V5903','V6514','V7117','V7740','V8402','V9033','V10558','V11702','V13102','V14200','V15254','V16755','V18193','V19493','V20793','V22570'},repmat({''},1,8)]; % working now (1970-1993)
    WUweeks2=[{'',''},{'V1336','V2042','V2642','V3159','V3575','V4030'},{'V4568','V5470','V5997','V6570','V7172','V7820','V8481','V9118','V10626','V11799','V13195','V14291','V15401','V16916','V18340','V19640','V20940','V22736'},repmat({''},1,8)]; % not working now (1970-1993)
    WUweeks3=[repmat({''},1,17),{'V11755','V13151','V14249','V15322','V16837','V18261','V19561','V20861','V22648','ER2328','ER5327','ER7423','ER10341','ER13480','ER17519'},{'',''}]; % last worked before the prior year (1985-2001)
    WUdays1=[repmat({''},1,26),{'ER2190','ER5189','ER7285','ER10200','ER13331','ER17354'},{'',''}];   % working now, days (1994-2001)
    WUweeks4=[repmat({''},1,26),{'ER2191','ER5190','ER7286','ER10201','ER13332','ER17356'},{'',''}];  % working now, weeks
    WUmonths1=[repmat({''},1,26),{'ER2192','ER5191','ER7287','ER10202','ER13333','ER17358'},{'',''}]; % working now, months
    WUdays2=[repmat({''},1,26),{'ER2435','ER5434','ER7530','ER10439','ER13584','ER17636'},{'',''}];   % not working now, days
    WUweeks5=[repmat({''},1,26),{'ER2436','ER5435','ER7531','ER10440','ER13585','ER17638'},{'',''}];  % not working now, weeks
    WUmonths2=[repmat({''},1,26),{'ER2437','ER5436','ER7532','ER10441','ER13586','ER17640'},{'',''}]; % not working now, months
    WUdaysU=[repmat({''},1,32),{'ER21318','ER25307'}];   % unemployment, days of time (2003-2005)
    WUweeksU=[repmat({''},1,32),{'ER21320','ER25309'}];  % unemployment, weeks
    WUmonthsU=[repmat({''},1,32),{'ER21322','ER25311'}]; % unemployment, months
    WUdaysL=[repmat({''},1,32),{'ER21311','ER25300'}];   % temporary layoff, days of work missed (2003-2005)
    WUweeksL=[repmat({''},1,32),{'ER21313','ER25302'}];  % temporary layoff, weeks
    WUmonthsL=[repmat({''},1,32),{'ER21315','ER25304'}]; % temporary layoff, months
    WUwhether1=[{'',''},{'V1290','V1996','V2594','V3127','V3542','V3995'},{'V4504','V5413','V5902','V6513','V7116','V7739','V8401','V9032','V10557','V11701','V13101','V14199','V15253','V16754','V18192','V19492','V20792','V22569','ER2188','ER5187','ER7283','ER10199','ER13330','ER17353'},{'ER21317','ER25306'}]; % working now / unemployment (2003-05)
    WUwhether2=[repmat({''},1,8),{'V4567','V5469','V5996','V6569','V7171','V7819','V8480','V9117','V10625','V11798','V13194','V14290','V15400','V16915','V18339','V19639','V20939','V22735','ER2433','ER5432','ER7528','ER10438','ER13583','ER17635'},{'ER21310','ER25299'}]; % not working now / temporary layoff (2003-05)
    WUwhether3=[repmat({''},1,17),{'V11754','V13150','V14248','V15321','V16836','V18260','V19560','V20860','V22647','ER2327','ER5326','ER7422','ER10340','ER13479','ER17518'},{'',''}]; % last worked before the prior year
    WUamounts={WUweeks1,WUweeks2,WUweeks3,WUdays1,WUweeks4,WUmonths1,WUdays2,WUweeks5,WUmonths2,WUdaysU,WUweeksU,WUmonthsU,WUdaysL,WUweeksL,WUmonthsL};
    WUtoweeks=[1,1,1,1/5,1,52/12,1/5,1,52/12,1/7,1,52/12,1/5,1,52/12]; % multiply the reported amount by this to get weeks
    WUnacode=[98,98,98,998,98,98,998,98,98,998,98,98,998,98,98];      % reported amounts at or above this are DK/NA
    PSIDpanel.weeksunemp=zeros(size(PSIDpanel.hoursworked));
    PSIDpanel.weeksunemp(:,WUcols<=1969)=NaN; % not asked in 1968-1969
    for tt=1:numel(WUcols)
        for cc=1:numel(WUamounts)
            if ~isempty(WUamounts{cc}{tt})
                amount_tt=PSIDpanelmatrixfromVarNames(PSIDrawdata,WUamounts{cc}(tt));
                amount_tt(amount_tt>=WUnacode(cc))=NaN;
                PSIDpanel.weeksunemp(:,tt)=PSIDpanel.weeksunemp(:,tt)+WUtoweeks(cc)*amount_tt;
            end
        end
        WUwhetherlist={WUwhether1{tt},WUwhether2{tt},WUwhether3{tt}};
        for cc=1:3
            if ~isempty(WUwhetherlist{cc})
                whether_tt=PSIDpanelmatrixfromVarNames(PSIDrawdata,WUwhetherlist(cc));
                PSIDpanel.weeksunemp(whether_tt==8 | whether_tt==9,tt)=NaN;
            end
        end
    end
    PSIDpanel.weeksunemp=min(PSIDpanel.weeksunemp,52);

    % HourlyEarningsVarNames={'V337','V871','V1567','V2279','V2906','V3275','V3695','V4174','V5050','V5631','V6178','V6771','V7417','V8069','V8693','V9379','V11026','V12377','V13629','V14676','V16150','V17536','V18887','V20187','V21493','ER4148','ER6988','ER9239','ER12217','ER16514','ER20451','ER24137','ER28003'}; % [07]ER40993 [09]ER46901 [11]ER52309 [13]ER58118 [15]ER65315 [17]ER71392 [19]ER77414
    % PSIDpanel.hourlywage=PSIDpanelmatrixfromVarNames(PSIDrawdata,HourlyEarningsVarNames);
    % Note: I don't use this at it is "V74 1967 Income from Labor - HEAD / V47
    % 1967 Hours of Work for Money - HEAD", so is not the same income
    % definition as I use, which includes everything like bonuses,
    % self-employment income, etc.

    GenderVarNames={'V119','V1010','V1240','V1943','V2543','V3096','V3509','V3922','V4437','V5351','V5851','V6463','V7068','V7659','V8353','V8962','V10420','V11607','V13012','V14115','V15131','V16632','V18050','V19350','V20652','V22407','ER2008','ER5007','ER7007','ER10010','ER13011','ER17014','ER21018','ER25018'}; % [07]ER36018 [09]ER42018 [11]ER47318 [13]ER53018 [15]ER60018 [17]ER66018 [19]ER72018
    PSIDpanel.gender_head=PSIDpanelmatrixfromVarNames(PSIDrawdata,GenderVarNames);

    RaceVarNames={'V181','V801','V1490','V2202','V2828','V3300','V3720','V4204','V5096','V5662','V6209','V6802','V7447','V8099','V8723','V9408','V11055','V11938','V13565','V14612','V16086','V17483','V18814','V20114','V21420','V23276','ER3944','ER6814','ER9060','ER11848','ER15928','ER19989','ER23426','ER27393'}; % [07]ER40565 [09]ER46543 [11]ER51904 [13]ER57659 [15]ER64810 [17]ER70882 [19]ER76897
    PSIDpanel.race_head=PSIDpanelmatrixfromVarNames(PSIDrawdata,RaceVarNames);

    AgeVarNames={'V117','V1008','V1239','V1942','V2542','V3095','V3508','V3921','V4436','V5350','V5850','V6462','V7067','V7658','V8352','V8961','V10419','V11606','V13011','V14114','V15130','V16631','V18049','V19349','V20651','V22406','ER2007','ER5006','ER7006','ER10009','ER13010','ER17013','ER21017','ER25017'}; % [07]ER36017 [09]ER42017 [11]ER47317 [13]ER53017 [15]ER60017 [17]ER66017 [19]ER72017
    PSIDpanel.age_head=PSIDpanelmatrixfromVarNames(PSIDrawdata,AgeVarNames);

    % NOTE: THIS DATA ONLY STARTS IN 1975, THEN MISSES 85-90.
    YearsOfEducationVarNames={'V4093','V4684','V5608','V6157','V6754','V7387','V8039','V8663','V9349','V10996','V20198','V21504','V23333','ER4158','ER6998','ER9249','ER12222','ER16516','ER20457','ER24148','ER28047'}; % [07]ER41037 [09]ER46981 [11]ER52405 [13]ER58223 [15]ER65459 [17]ER71538 [19]ER77599
    PSIDpanel.yrseduc_raw=PSIDpanelmatrixfromVarNames(PSIDrawdata,YearsOfEducationVarNames);
    PSIDpanel.yrseduc=nan(size(PSIDpanel.income));
    PSIDpanel.yrseduc(:,8:17)=PSIDpanel.yrseduc_raw(:,1:10); % 75-84, inclusive
    PSIDpanel.yrseduc(:,24:end)=PSIDpanel.yrseduc_raw(:,11:end); % 91-05, inclusive
    PSIDpanel=rmfield(PSIDpanel,'yrseduc_raw');
    % % Because we are going to drop those missing the years of education, I fill them in for everyone who is 'unchanged' from 84 to 91.
    % countfill=0;
    % for ii=1:10 %size(PSIDpanel.yrseduc,1)
    %     [PSIDpanel.yrseduc(ii,17),PSIDpanel.yrseduc(ii,24)]
    %     if PSIDpanel.yrseduc(ii,17)==PSIDpanel.yrseduc(ii,24)
    %         PSIDpanel.yrseduc(ii,18:23)=PSIDpanel.yrseduc(ii,17)*ones(1,6);
    %         countfill=countfill+1;
    %     end
    % end
    % countfill is 3100 that get filled, just 10%

    % Alternative is 'Education' which uses brackets rather than number of years (covers 1968 to 1990)
    EducationBracketsVarNames={'V313','V794','V1485','V2197','V2823','V3241','V3663','V4198','V5074','V5647','V6194','V6787','V7433','V8085','V8709','V9395','V11042','V12400','V13640','V14687','V16161','V17545','V18898'}; % 1968-1990
    % I can use this to fill in the gaps (put the max of what the bracket
    % implies and the first number observed for the temporarly-next-observed actual
    % years of education data.
    educbrackets=PSIDpanelmatrixfromVarNames(PSIDrawdata,EducationBracketsVarNames);
    % Convert the brackets to years based on the max years corresponding to each bracket.
    for ii=1:numel(educbrackets)
        temp=educbrackets(ii);
        if temp==0 || temp==1
            temp=5; % 0:  0 - 5 grades and has difficulty reading
            % 1:  0 - 5 grades, no difficulty reading
        elseif temp==2
            temp=8; % 2:  6 - 8 grades
        elseif temp==3
            temp=11;% 3:  9 - 11 grades
        elseif temp==4 || temp==5
            temp=12; % 4:  12 grades (completed high school)
            % 5:  12 grades plus non-academic training
        elseif temp==6
            temp=14; % 6: College, no degree
        elseif temp==7
            temp=16; % 7: College, bachelors degree (A.B., B.S., etc.)
        elseif temp==8
            temp=18; % College, advanced or professional degrees (M.A., Ph.D., LLB, BD, M.S., etc.)
        elseif temp==9
            temp=nan;
        end
        educbrackets(ii)=temp;
    end
    for ii=1:size(PSIDpanel.yrseduc,1)
        for tt=1:7
            if educbrackets(ii,tt)<=PSIDpanel.yrseduc(ii,8)
                PSIDpanel.yrseduc(ii,tt)=educbrackets(ii,tt);
            elseif ~isnan(educbrackets(ii,tt))
                PSIDpanel.yrseduc(ii,tt)=PSIDpanel.yrseduc(ii,8); % If bracket exceeds next obs, then use next obs
            end
        end
        for tt=18:23
            if educbrackets(ii,tt)<=PSIDpanel.yrseduc(ii,24)
                PSIDpanel.yrseduc(ii,tt)=educbrackets(ii,tt);
            elseif ~isnan(educbrackets(ii,tt))
                PSIDpanel.yrseduc(ii,tt)=PSIDpanel.yrseduc(ii,24); % If bracket exceeds next obs, then use next obs
            end
        end
    end

    % % Household identifier
    % % Kaplan (2012) means what PSID calls the 'Family Number' (has the 3000 and below is main sample property that he wants it for)
    % HHidentVarNames={'V3','V442','V1102','V1802','V2402','V3002','V3402','V3802','V4302','V5202','V5702','V6302','V6902','V7502','V8202','V8802','V10002','V11102','V12502','V13702','V14802','V16302','V17702','V19002','V20302','V21602','ER2002','ER5002','ER7002','ER10002','ER13002','ER17002','ER21002','ER25002'}; % [07]ER36002 [09]ER42002 [11]ER47302 [13]ER53002 [15]ER60002 [17]ER66002 [19]ER72002
    % PSIDpanel.hhidentifier=PSIDpanelmatrixfromVarNames(PSIDrawdata,HHidentVarNames);

    % Household identifier
    % Kaplan (2012) means what PSID calls the 'Family Number' (has the 3000 and below is main sample property that he wants it for)
    % 1968 FAMILY IDENTIFIER (data is just 1969-onwards) % ER7005G
    FamilyIdentifierVarNames={'V3','V534','V1230','V1932','V2533','V3085','V3497','V3909','V4423','V5336','V5835','V6446','V7050','V7642','V8335','V8943','V10400','V11581','V12988','V14090','V15105','V16605','V18021','V19321','V20621','V22400','ER2005G','ER5005G','ER7005G','ER10005G','ER13019','ER17022','ER21009','ER25009'} %[07]ER36009 [09]ER42009 [11]ER47309 [13]ER53009 [15]ER60009 [17]ER66009 [19]ER72009
    PSIDpanel.hhidentifier=PSIDpanelmatrixfromVarNames(PSIDrawdata,FamilyIdentifierVarNames);
    % This data does not include, 1968, so I have arbitrarily added V3 for 1968. I think this will do the right thing, but not certain.

    % Per-wave relationship-to-head (from the PSID Individual file).
    % Needed because the extract is now person-year layout (one row per
    % individual per wave; family-level variables get broadcast to every
    % family member), so Kaplan's restriction (ii) "keep only heads" is
    % now a real filter rather than a no-op. Head = code 1 (1968-1982)
    % or code 10 (1983 onward).
    ReltoHeadVarNames={'ER30003','ER30022','ER30045','ER30069','ER30093', ...
                       'ER30119','ER30140','ER30162','ER30190','ER30219', ...
                       'ER30248','ER30285','ER30315','ER30345','ER30375', ...
                       'ER30401','ER30431','ER30465','ER30500','ER30537', ...
                       'ER30572','ER30608','ER30644','ER30691','ER30735', ...
                       'ER30808','ER33103','ER33203','ER33303','ER33403', ...
                       'ER33503','ER33603','ER33703','ER33803'}; %[07]ER33903 [09]ER34003 [11]ER34103 [13]ER34203 [15]ER34303 [17]ER34503 [19]ER34703
    PSIDpanel.reltohead=PSIDpanelmatrixfromVarNames(PSIDrawdata,ReltoHeadVarNames);

    %% Scrub PSID missing-value sentinels to NaN.
    % PSID marks Don't-Know / Refused / Inappropriate with all-9s numeric
    % codes whose width depends on the variable's own width. If we leave
    % them in place they get treated as real dollar amounts / real hours
    % / real years and pollute everything downstream (deflation, Pareto
    % top-code fit, sample restrictions, moments). Convert them to NaN
    % here, before any derivation.
    %
    % - Monetary variables (head/spouse income): NA codes are values
    %   >= 9,999,998 (covers 7-digit 9999998/9999999 sentinels that
    %   appeared in the ER-coded waves from 1994 onward, plus any
    %   8- or 9-digit variants). No PSID respondent has ever earned
    %   that much in nominal terms.
    % - Hours worked: NA codes are values >= 9998 (annual hours cap out
    %   near 8760 in reality).
    PSIDpanel.income(PSIDpanel.income >= 9999998)                 = NaN;
    PSIDpanel.spouseincome(PSIDpanel.spouseincome >= 9999998)     = NaN;
    PSIDpanel.hoursworked(PSIDpanel.hoursworked >= 9998)          = NaN;

    %% Sample weights (PSID Family-level weight, by wave)
    % Kaplan (2012) pg 503: "I use the individual weights in all
    % calculations." IDs sourced from ./Data/PSID/J363516_codebook.xml.
    % Cross-sectional family weight is used where the extract carries
    % one; where it doesn't (1993, 1995) we fall back to the longitudinal
    % CORE weight, which for the SRC-only Kaplan sample is nearly
    % equivalent up to attrition adjustment. 2005 uses the CORE/IMMIGRANT
    % family weight (the only 2005 family weight in the extract).
    WeightVarNames={
        'V439','V1014','V1609','V2321','V2968','V3301','V3721','V4224',    ... % 1968-1975  FAMILY WEIGHT
        'V5099','V5665','V6212','V6805','V7451','V8103','V8727','V9433',   ... % 1976-1983  FAMILY WEIGHT
        'V11079','V12446','V13687','V14737','V16208','V17612','V18943',    ... % 1984-1990  FAMILY WEIGHT
        'V20243','V21547',                                                 ... % 1991-1992  CORE FAMILY WEIGHT
        'V23361','ER4160','ER7000','ER9251','ER12224',                     ... % 1993-1997  (1993, 1995 longitudinal CORE)
        'ER16519','ER20459','ER24180','ER28078'                            ... % 1999, 2001, 2003 X-SEC; 2005 CORE/IMM #1
        };
    assert(numel(WeightVarNames)==numel(PSIDsampleyears), ...
        'WeightVarNames length must match PSIDsampleyears (%d expected)', numel(PSIDsampleyears));
    PSIDpanel.weight=nan(size(PSIDpanel.income));
    for tt=1:numel(WeightVarNames)
        vn=WeightVarNames{tt};
        if isempty(vn), continue, end
        if ~isfield(PSIDrawdata, vn)
            warning('PSID weight: variable %s (%d) not in extract; skipping', vn, PSIDsampleyears(tt));
            continue
        end
        PSIDpanel.weight(:,tt)=PSIDpanelmatrixfromVarNames(PSIDrawdata,{vn});
    end

    %% Wealth supplement (1984, 1989, 1994, 1999, 2001, 2003, 2005)
    % Kaplan (2012) pg 477: total net wealth from the PSID wealth
    % supplement (administered to a sub-sample in these 7 waves), with
    % home equity included ("WEALTH2"). IDs sourced from
    % ./Data/PSID/J363516_codebook.xml. The S-prefix pattern is
    % continuous across all 7 supplement years.
    WealthVarNamesByYear=struct( ...
        'y1984', 'S117', ...   % IMP WEALTH W/ EQUITY (WEALTH2) 84
        'y1989', 'S217', ...   % IMP WEALTH W/ EQUITY (WEALTH2) 89
        'y1994', 'S317', ...   % IMP WEALTH W/ EQUITY (WEALTH2) 94
        'y1999', 'S417', ...   % IMP WEALTH W/ EQUITY (WEALTH2) 99
        'y2001', 'S517', ...   % IMP WEALTH W/ EQUITY (WEALTH2) 01
        'y2003', 'S617', ...   % IMP WEALTH W/ EQUITY (WEALTH2) 03
        'y2005', 'S717');      % IMP WEALTH W/ EQUITY (WEALTH2) 05
    PSIDpanel.wealth=nan(size(PSIDpanel.income));
    wealthYears=[1984, 1989, 1994, 1999, 2001, 2003, 2005];
    for yy=wealthYears
        vn=WealthVarNamesByYear.(sprintf('y%d', yy));
        if isempty(vn)
            warning('PSID wealth: no variable ID set for %d; column stays NaN', yy);
            continue
        end
        if ~isfield(PSIDrawdata, vn)
            warning('PSID wealth: variable %s (%d) not in extract; skipping', vn, yy);
            continue
        end
        yrCol=find(PSIDsampleyears==yy, 1);
        PSIDpanel.wealth(:,yrCol)=PSIDpanelmatrixfromVarNames(PSIDrawdata,{vn});
    end

    %% Weight / wealth load summary
    % One-line report of which years landed. Missing lists are the years
    % whose column is entirely NaN after the loops above.
    weightHave = any(~isnan(PSIDpanel.weight), 1);
    wealthHave = any(~isnan(PSIDpanel.wealth), 1);
    missingWeightYrs = PSIDsampleyears(~weightHave);
    missingWealthYrs = intersect(wealthYears, PSIDsampleyears(~wealthHave));
    fprintf('PSID weight columns populated: %2d of %2d', sum(weightHave), numel(PSIDsampleyears));
    if isempty(missingWeightYrs), fprintf('\n'); else
        fprintf('  (missing: %s)\n', strtrim(sprintf('%d ', missingWeightYrs)));
    end
    fprintf('PSID wealth columns populated: %2d of  7', sum(wealthHave & ismember(PSIDsampleyears, wealthYears)));
    if isempty(missingWealthYrs), fprintf('\n'); else
        fprintf('  (missing: %s)\n', strtrim(sprintf('%d ', missingWealthYrs)));
    end

    %% Education buckets and race dummy for the first-stage regression
    % Kaplan (2012) pg 478: "a full set of experience dummies, four
    % education dummies interacted with either year or cohort dummies
    % (see below) and race dummies."
    %
    % educbucket: 1 = less than HS (<12 years), 2 = HS (12 years),
    %             3 = some college (13-15 years), 4 = college+ (16+).
    %             NaN propagates from missing yrseduc.
    PSIDpanel.educbucket=nan(size(PSIDpanel.yrseduc));
    PSIDpanel.educbucket(PSIDpanel.yrseduc<12)                            =1;
    PSIDpanel.educbucket(PSIDpanel.yrseduc==12)                           =2;
    PSIDpanel.educbucket(PSIDpanel.yrseduc>=13 & PSIDpanel.yrseduc<=15)   =3;
    PSIDpanel.educbucket(PSIDpanel.yrseduc>=16)                           =4;
    %
    % iswhite: 1 if PSID head race code = 1 (white), 0 otherwise. NaN
    % where race_head is missing.
    PSIDpanel.iswhite=double(PSIDpanel.race_head==1);
    PSIDpanel.iswhite(isnan(PSIDpanel.race_head))=nan;

    %% Pareto top-coding correction for PSID head labor income.
    %
    % Controlled by workspace flag `paretoTopcode` (set in Kaplan2012.m).
    % When on, replaces each top-coded head-income observation with its
    % conditional Pareto mean, estimated wave by wave from the upper
    % tail of the non-censored distribution. The correction is applied
    % in NOMINAL terms (the topcodes were set in nominal dollars), and
    % the downstream CPI deflation and hourly-wage derivation then
    % carry through automatically. See paretoTopcodeCorrect.m for the
    % full procedure.
    if exist('paretoTopcode','var') && paretoTopcode==1
        fprintf('Pareto top-coding correction: PSID head labor income, %d waves\n', ...
                size(PSIDpanel.income,2));
        paretoOpts = struct('verbose', 1);
        [PSIDpanel.income, paretoAlphaIncome, paretoInfoIncome] = ...
            paretoTopcodeCorrect(PSIDpanel.income, paretoOpts);
    else
        paretoAlphaIncome = nan(1, size(PSIDpanel.income,2));
        paretoInfoIncome  = struct();
    end

    % Add in some things: hourly wage, potential labor market experience, and year.
    PSIDpanel.hourlywage=PSIDpanel.income./PSIDpanel.hoursworked;

    % Kaplan's Figure 8 margins: extensive hbar = share of the 52 weeks not lost to unemployment, intensive =
    % usual weekly hours over the weeks not unemployed (his pg 499: "the ratio of the two variables")
    PSIDpanel.hbar=(52-PSIDpanel.weeksunemp)/52;
    PSIDpanel.usualweeklyhours=PSIDpanel.hoursworked./(52-PSIDpanel.weeksunemp);
    PSIDpanel.hbar(PSIDpanel.weeksunemp>=52)=NaN;
    PSIDpanel.usualweeklyhours(PSIDpanel.weeksunemp>=52)=NaN;

    PSIDpanel.potentialworkexp=PSIDpanel.age_head-PSIDpanel.yrseduc-6; % Kaplan (2012), footnote 13 on pg 477: "potential labor experience (defined as age minus years of education minus 6)"

    PSIDpanel.year=ones(size(PSIDpanel.income,1),1)*PSIDsampleyears;

    %% Deflate the nominal income / wage series to real terms via CPI-U.
    % CPI-U (FRED series CPIAUCSL) is the standard deflator for income
    % series. We pull annual averages (frequency 'a' so the FRED API
    % aggregates the monthly series by mean) for the years that appear in
    % PSIDsampleyears and rescale to a fixed base year. We add `real_*`
    % siblings rather than overwriting the nominal fields, because the
    % subsequent sample-restriction step (x) still wants the *nominal*
    % wage to compare against the nominal federal minimum wage.
    cpi_base_year = 2000;
    CPI = getFredData('CPIAUCSL', '1968-01-01', '2005-12-31', 'lin', 'a');
    cpi_year_full   = year(CPI.Dates);                       % column of calendar years
    cpi_value_full  = CPI.Data;                              % column of annual CPI levels
    base_idx        = find(cpi_year_full == cpi_base_year, 1);
    [~, year_idx]   = ismember(PSIDsampleyears, cpi_year_full);
    deflator        = (cpi_value_full(year_idx) / cpi_value_full(base_idx))';  % 1 x nYears
    PSIDpanel.real_income       = PSIDpanel.income       ./ deflator;
    PSIDpanel.real_spouseincome = PSIDpanel.spouseincome ./ deflator;
    PSIDpanel.real_hourlywage   = PSIDpanel.hourlywage   ./ deflator;
    PSIDpanel.real_wealth       = PSIDpanel.wealth       ./ deflator;  % NaN columns remain NaN

    PSIDpanel_unrestricted=PSIDpanel; % Just keep a copy

    save ./Data/PSIDdata_unrestrictedsample.mat PSIDpanel_unrestricted cpi_base_year paretoAlphaIncome paretoInfoIncome

elseif fulldataload(1)==1
    load ./Data/PSIDdata_unrestrictedsample.mat
end

if fulldataload(1)>=1
    % Person identifier: the extract has one row per individual (columns are waves), so the row number
    % identifies the person; carried through the restrictions so a person's observations can be linked across
    % years (the autocovariances of Kaplan's wage process, Table 4)
    PSIDpanel_unrestricted.personid=repmat((1:size(PSIDpanel_unrestricted.income,1))',1,size(PSIDpanel_unrestricted.income,2));

    %% Impose the sample restrictions on PSID data
    panelvarnames=fieldnames(PSIDpanel_unrestricted);

    PSIDpanel=PSIDpanel_unrestricted; % This is just so that I can rerun it from scratch again (is superfluous on the first run, but allows me to play around)

    % Create the relevant part of Table 3 (keeps track of how many observations
    % are dropped as each restriction is imposed)
    Table3_PSIDobservations=nan(12,1); % the original, and 11 restrictions
    Table3_PSIDuniqueHHs=nan(12,1);

    Table3_PSIDobservations(1)=sum(~isnan(PSIDpanel_unrestricted.income(:)));
    % 'Unique households' counts distinct individuals (personid), as Kaplan's text describes the column ("5469
    % distinct individuals"); at the start, the individuals who are in a family in some wave
    Table3_PSIDuniqueHHs(1)=length(unique(PSIDpanel_unrestricted.personid(~isnan(PSIDpanel_unrestricted.hhidentifier))));

    % (i) retain only SRC sample (Households with identifiers of 3000 or below)
    keep1=logical(PSIDpanel.hhidentifier<=3000);
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel=rmfield(PSIDpanel,panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep1);
    end
    Table3_PSIDobservations(2)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(2)=length(unique(PSIDpanel.personid));

    % (ii) keep only heads of households.
    % With the extract in person-year layout, every family's rows are
    % duplicated across its members (head, wife, children, ...). Filter
    % to head observations only. Head = relation-to-head code 1
    % (1968-1982 coding) OR 10 (1983 onward coding).
    keep2=logical((PSIDpanel.reltohead==1) | (PSIDpanel.reltohead==10));
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep2);
    end
    Table3_PSIDobservations(3)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(3)=length(unique(PSIDpanel.personid));

    % (iii) keep only males
    keep3=logical(PSIDpanel.gender_head==1); % 1=male, 2=female
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep3);
    end
    Table3_PSIDobservations(4)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(4)=length(unique(PSIDpanel.personid));

    % (iv) drop observations with missing data on years of education;
    keep4=logical(~isnan(PSIDpanel.yrseduc));
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep4);
    end
    Table3_PSIDobservations(5)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(5)=length(unique(PSIDpanel.personid));

    % (v) drop 1968 and 1969 wages
    keep5=~logical((PSIDpanel.year==1968)+(PSIDpanel.year==1969));
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep5);
    end
    Table3_PSIDobservations(6)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(6)=length(unique(PSIDpanel.personid));

    % (vi) keep only individuals aged between 20 and 60
    keep6=logical((PSIDpanel.age_head>=20).*(PSIDpanel.age_head<=60));
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep6);
    end
    Table3_PSIDobservations(7)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(7)=length(unique(PSIDpanel.personid));

    % (vii) keep only individuals with between 3 and 38 years of potential labor market experience
    keep7=logical((PSIDpanel.potentialworkexp>=3).*(PSIDpanel.potentialworkexp<=38));
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep7);
    end
    Table3_PSIDobservations(8)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(8)=length(unique(PSIDpanel.personid));

    % (viii) drop households with a second earner who earned at least half the amount earned by the male head
    keep8a=((PSIDpanel.income./PSIDpanel.spouseincome)>2);
    keep8b=isnan(PSIDpanel.spouseincome); % This is so we don't drop observations where there is no spousal income observed
    keep8=logical((keep8a+keep8b)>0);
    % Kaplan's Figure 11 compares this single-earner sample with the two-earner households and the full sample,
    % so keep a copy without the screen (flagging the single earners); the remaining screens are applied to it
    % below
    PSIDpanel_allearners=PSIDpanel;
    PSIDpanel_allearners.singleearner=keep8;
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep8);
    end
    Table3_PSIDobservations(9)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(9)=length(unique(PSIDpanel.personid));

    % (ix) keep only individuals who worked between 520 and 5200 hours during the calendar year
    keep9=logical((PSIDpanel.hoursworked>=520).*(PSIDpanel.hoursworked<=5200));
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep9);
    end
    Table3_PSIDobservations(10)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(10)=length(unique(PSIDpanel.personid));

    % (x) drop observations where the nominal wage is less than half the corresponding minimum wage for that year
    % Get data: Federal Minimum Hourly Wage for Nonfarm Workers for the United States
    MinWage = getFredData('FEDMINNFRWG', '1968-01-01', '2005-12-31','lin','a');
    MinWage_PSID=MinWage.Data;
    MinWage_PSID=MinWage_PSID(logical([ones(1,30),0,1,0,1,0,1,0,1])); % Annual 1968-1997, then biannual (1999, 2001, 2003, 2005) following the PSID data
    keep10=zeros(size(PSIDpanel.hourlywage)); % Note that by this point it is a column vector of what remains in the restricted sample
    for ii=1:length(keep10)
        currentyear=PSIDpanel.year(ii);
        %     ind=find(PSIDsampleyears,currentyear);
        if PSIDpanel.hourlywage(ii)>=0.5*MinWage_PSID(logical(PSIDsampleyears==currentyear))
            keep10(ii)=1;
        end
    end
    keep10=logical(keep10);
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep10);
    end
    Table3_PSIDobservations(11)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(11)=length(unique(PSIDpanel.personid));

    % (xi) drop 13 observations with earings greater than $1,000,000.
    keep11=logical(PSIDpanel.income<=1000000);
    for vv=1:length(panelvarnames)
        temp=PSIDpanel.(panelvarnames{vv});
        PSIDpanel.(panelvarnames{vv})=temp(keep11);
    end
    Table3_PSIDobservations(12)=numel(PSIDpanel.income);
    Table3_PSIDuniqueHHs(12)=length(unique(PSIDpanel.personid));

    % The same screens (ix)-(xi) on the copy without the one-primary-earner screen (Figure 11); each screen is
    % row by row, so applying them together is the same as applying them in turn
    keepAE=(PSIDpanel_allearners.hoursworked>=520) & (PSIDpanel_allearners.hoursworked<=5200);
    for ii=1:length(keepAE)
        if keepAE(ii)
            keepAE(ii)=(PSIDpanel_allearners.hourlywage(ii)>=0.5*MinWage_PSID(PSIDsampleyears==PSIDpanel_allearners.year(ii)));
        end
    end
    keepAE=keepAE & (PSIDpanel_allearners.income<=1000000);
    allearnervarnames=fieldnames(PSIDpanel_allearners);
    for vv=1:length(allearnervarnames)
        temp=PSIDpanel_allearners.(allearnervarnames{vv});
        PSIDpanel_allearners.(allearnervarnames{vv})=temp(keepAE);
    end
    if nnz(PSIDpanel_allearners.singleearner)~=numel(PSIDpanel.income)
        error('Kaplan2012_EmpiricalMoments_PSID: the single earners of the all-earners panel (%d) should be exactly the restricted sample (%d)',nnz(PSIDpanel_allearners.singleearner),numel(PSIDpanel.income))
    end

    % Counts for Kaplan's Table 3 (pg 502): element 1 is the full extract, then the count remaining after each
    % restriction in the order above (SRC, heads, males, education, 1968-69 waves, age, experience, one primary
    % earner, hours, minimum wage, earnings); Kaplan2012_Tables maps them onto his rows
    save ./SavedOutput/Kaplan2012_Table3counts_PSID.mat Table3_PSIDobservations Table3_PSIDuniqueHHs

    save ./Data/PSIDdata_restrictedsample.mat PSIDpanel PSIDpanel_allearners cpi_base_year paretoAlphaIncome paretoInfoIncome

%%    Not done (PSID side)
%
% Top-coding correction by fitted Pareto tail (described in comment block at L65-69, not implemented)
% Nominal-to-real conversion (this is the open question flagged at the top of Kaplan2012.m:44-46)
% PSID wealth supplement (1984, 89, 94, 99, 01, 03, 05) — not loaded; only income/hours
% Sample weights — variable IDs are listed in a comment at L230 but not extracted
% Race coding into the dummies needed by the regression
% No regression run, no residuals saved, no life-cycle means computed, no covariance/autocovariance profiles, no bootstrap

else
    load ./Data/PSIDdata_restrictedsample.mat
    % load ./Data/PSIDdata_unrestrictedsample.mat
end


%% Build PSID-sourced target moments (Steps 1-6)
% The moment assembly lives in Kaplan2012_PSIDMomentsFromPanel (factored
% out so the bootstrap, Kaplan2012_BootstrapMoments, can re-run it per
% cluster-resampling draw by perturbing PSIDpanel.weight):
%   Step 1  first-stage residual regressions
%   Step 2  mean life-cycle profiles (experience-dummy coefficients)
%   Step 3  variance profiles (within-experience residual variance)
%   Step 4  autocovariance profiles (approximate person tracking:
%           hhidentifier + age-consistency; rigorous ER30001+ER30002
%           merge is the documented follow-up)
%   Step 5  cross-covariances (wealth x wage, wealth x hours)
%   Step 6  wealth Lorenz + Gini (age-conditional and pooled)
[TargetMoments_PSID, resWage] = Kaplan2012_PSIDMomentsFromPanel(PSIDpanel);

%% Step 7: initial wealth distribution parameters
% Refit of Kaplan's age-1 wealth endowment distribution (mass at/below
% zero by alpha quintile + lognormals either side of zero + correlation
% with alpha) from the net worth of experience-3-to-5 households. Not a
% target moment: this is a calibrated model INPUT, used by Kaplan2012.m
% to construct jequaloneDist. Saved alongside TargetMoments_PSID by the
% driver.
InitialWealthParams = Kaplan2012_InitialWealthDist(PSIDpanel, resWage);


