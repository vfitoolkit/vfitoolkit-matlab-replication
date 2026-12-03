function PSID=STY2004_PSIDDataWork(psidJobName,variableMapFile)
% Earnings data for STY2004 Figures 1-5, and the age profile of mean earnings used to set kappa_h.
%
% STY2004 Appendix A: PSID family and individual files, waves 1969-1992 (income years 1968-1991).
%   - Overlapping 3-year panels with base years 1968,...,1989 (STY2004: 22): the panel with base year b
%     holds income years b, b+1, b+2 (waves b+1, b+2, b+3). Head-and-wife transfers (the V1220 series)
%     start in the 1970 wave, so the base-year-1968 panel is empty and there are 21 panels.
%   - Household earnings = head labor income + wife labor income + transfers of head and wife (the PSID
%     'transfer income of head and wife'; STY: "the 1968 variable name, for instance, is V1220", the
%     lion's share being unemployment insurance, workers compensation and transfers from nonhousehold
%     family members). STY2004 say they then divide by the number of household members; we do NOT: on our
%     PSID data earnings per member give a variance profile rising only 0.35 from age 27 to 58, against
%     about 0.6 in STY2004 Fig 1, while household earnings rise 0.59 (checked 2026-11-30; cohort method,
%     SEO sample and panel requirement do not close the gap). Family size is still read (it is in the
%     variable map) but not used. STY deflate by the CPI;
%     every statistic below is computed within calendar-year cells or with year dummies, so the deflator
%     drops out and is not applied.
%   - A household enters the panel with base year b if, for b and the two following years: (a) earnings
%     are positive each year, (b) earnings growth between consecutive years is between 1/20 and 20.
%     Households from the Survey of Economic Opportunity (SEO, the low-income oversample) are excluded; we
%     keep the SRC core sample only (1968 interview number <= 2930), which also excludes the Latino sample
%     added in 1990.
%   - Male and female heads both kept, changes in family structure allowed. A household is followed
%     through its head: the same individual is head (sequence number 1, relationship to head 1 or 10) in
%     all three waves.
%   - The cross-section used for the variances is the base-year observation of each panel (so each
%     calendar year 1968-1989 contributes one cross-section). Age of head = age at the interview of wave
%     b+1 minus one (the age during income year b); cohort = b minus age.
%
% Age profile of variances (Appendix A.2): y = log earnings demeaned within (cohort, year) cells; OLS of
% y^2 on age dummies (all) and cohort dummies (one dropped); age effects shifted so the value at age 42 is
% E[y^2|age 42]. Same for each education group (Figure 2): head education bracket at wave b+1 (PSID
% 1968-1990 bracket coding: 1 0-5 grades, 2 6-8, 3 9-11, 4 12, 5 12 plus nonacademic training, 6 college
% no degree, 7 BA, 8 advanced degree, 9 NA). Groups: no high school = {1,2,3}, high school = {4,5,6},
% college = {7,8}.
%
% Mean earnings profile (STY2004 Section 3.1: kappa_h "set so that the expected earnings profile matches
% the age-specific level of means from the PSID"): log of mean earnings in each (age, year) cell,
% regressed (weighted by cell size) on age dummies and year dummies; the age effects for ages 22-64 are
% smoothed with a cubic in age.
%
% Inputs: psidJobName, e.g. './Data/PSID/J123456' (ImportPSIDdata format: .txt, _codebook.xml, _sps.txt);
%         variableMapFile, the csv mapping each concept to its PSID variable name in each wave 1968-1992.

VarMap=readtable(variableMapFile,'ReadRowNames',true,'TextType','string','Delimiter',',');
waveYears=1968:1992;
conceptsNeeded={'InterviewNumber','SequenceNumber','RelationToHead','AgeOfHead','HeadLaborIncome','WifeLaborIncome','EducationBracketHead','FamilySize','TransferIncomeHeadWife'};
for cc=1:length(conceptsNeeded)
    names=VarMap{conceptsNeeded{cc},:};
    if any(names=="TBD")
        error('STY2004_PSIDDataWork: %s still has TBD entries in %s; fill in the PSID variable names from the extract codebook first',conceptsNeeded{cc},variableMapFile)
    end
end

PSIDraw=ImportPSIDdata(psidJobName);

% Panels: rows are individuals, columns are waves 1968-1992 ('' entries, e.g. no 1968 sequence number, give NaN)
nInd=length(PSIDraw.ER30001.value);
Panel=struct();
for cc=1:length(conceptsNeeded)
    names=VarMap{conceptsNeeded{cc},:};
    M=nan(nInd,length(waveYears));
    for ww=1:length(waveYears)
        if strlength(names(ww))>0
            M(:,ww)=PSIDpanelmatrixfromVarNames(PSIDraw,{char(names(ww))});
        end
    end
    Panel.(conceptsNeeded{cc})=M;
end
id1968=PSIDpanelmatrixfromVarNames(PSIDraw,{'ER30001'});
clear PSIDraw

% Head in a wave: 1968 has no sequence number, relationship code 1; later waves sequence number 1 and
% relationship 1 (to 1982) or 10 (1983 on)
isHead=false(nInd,length(waveYears));
isHead(:,1)=(Panel.RelationToHead(:,1)==1) & (Panel.InterviewNumber(:,1)>0);
isHead(:,2:end)=(Panel.SequenceNumber(:,2:end)==1) & ismember(Panel.RelationToHead(:,2:end),[1,10]) & (Panel.InterviewNumber(:,2:end)>0);

% Household earnings reported in wave w, for income year w-1 (labor income and transfer top codes, 99,999 etc,
% are '$X or more' and are kept as amounts)
earn=Panel.HeadLaborIncome+Panel.WifeLaborIncome+Panel.TransferIncomeHeadWife;
SRC=(id1968<=2930);

baseYears=1968:1989;
y_all=[]; age_all=[]; year_all=[]; educ_all=[]; earnlevel_all=[];
nPanelObs=zeros(length(baseYears),1);
for bb=1:length(baseYears)
    w1=find(waveYears==baseYears(bb)+1); % wave reporting income year b
    w2=w1+1; w3=w1+2;
    e1=earn(:,w1); e2=earn(:,w2); e3=earn(:,w3);
    keep=SRC & isHead(:,w1) & isHead(:,w2) & isHead(:,w3) & (e1>0) & (e2>0) & (e3>0) ...
        & (e2./e1<=20) & (e2./e1>=1/20) & (e3./e2<=20) & (e3./e2>=1/20);
    nPanelObs(bb)=nnz(keep);
    y_all=[y_all; log(e1(keep))]; %#ok<AGROW>
    earnlevel_all=[earnlevel_all; e1(keep)]; %#ok<AGROW>
    age_all=[age_all; Panel.AgeOfHead(keep,w1)-1]; %#ok<AGROW>
    year_all=[year_all; baseYears(bb)*ones(nnz(keep),1)]; %#ok<AGROW>
    educ_all=[educ_all; Panel.EducationBracketHead(keep,w1)]; %#ok<AGROW>
end
fprintf('PSID: %i household-year observations in the 22 base-year cross-sections (1968-1989) \n',length(y_all))
fprintf('PSID: base-year sample sizes: %s \n',num2str(nPanelObs'))

sel=(age_all>=22) & (age_all<=75);
y_all=y_all(sel); earnlevel_all=earnlevel_all(sel); age_all=age_all(sel); year_all=year_all(sel); educ_all=educ_all(sel);
cohort_all=year_all-age_all;
educgroup=nan(size(educ_all));
educgroup(ismember(educ_all,[1,2,3]))=1;
educgroup(ismember(educ_all,[4,5,6]))=2;
educgroup(ismember(educ_all,[7,8]))=3;

PSID.ages=(22:75)';
PSID.varlogearn=nan(length(PSID.ages),1);
PSID.varlogearn_educ=nan(length(PSID.ages),3);
PSID.nobs=zeros(length(PSID.ages),1);
PSID.nobs_educ=zeros(length(PSID.ages),3);
% gg=0 is all households, gg=1,2,3 the education groups
for gg=0:3
    if gg==0
        s=true(size(y_all));
    else
        s=(educgroup==gg);
    end
    y=y_all(s); h=age_all(s); c=cohort_all(s); t=year_all(s);
    [~,~,cellid]=unique([c,t],'rows');
    cellmean=accumarray(cellid,y)./accumarray(cellid,1);
    y=y-cellmean(cellid);
    ysq=y.^2;
    [ageVals,~,ageid]=unique(h);
    [~,~,cohid]=unique(c);
    nAge=length(ageVals); nCoh=max(cohid);
    X=[sparse(1:length(ysq),ageid,1,length(ysq),nAge), sparse(1:length(ysq),cohid,1,length(ysq),nCoh)];
    X=X(:,[1:nAge,nAge+2:nAge+nCoh]);
    coeffs=(X'*X)\(X'*ysq);
    b=coeffs(1:nAge);
    m=mean(ysq(h==42));
    b=b+(m-b(ageVals==42));
    [tf,loc]=ismember(PSID.ages,ageVals);
    nobs=accumarray(ageid,1);
    if gg==0
        PSID.varlogearn(tf)=b(loc(tf));
        PSID.nobs(tf)=nobs(loc(tf));
    else
        PSID.varlogearn_educ(tf,gg)=b(loc(tf));
        PSID.nobs_educ(tf,gg)=nobs(loc(tf));
    end
end

% Mean earnings by age: log of (age,year) cell means on age and year dummies, weighted by cell counts
[cells,~,cellid]=unique([age_all,year_all],'rows');
cellcount=accumarray(cellid,1);
logcellmean=log(accumarray(cellid,earnlevel_all)./cellcount);
[ageVals,~,ageid]=unique(cells(:,1));
[~,~,yearid]=unique(cells(:,2));
nAge=length(ageVals); nYear=max(yearid);
X=[sparse(1:size(cells,1),ageid,1,size(cells,1),nAge), sparse(1:size(cells,1),yearid,1,size(cells,1),nYear)];
X=X(:,[1:nAge,nAge+2:nAge+nYear]);
Wt=spdiags(cellcount,0,size(cells,1),size(cells,1));
coeffs=(X'*Wt*X)\(X'*Wt*logcellmean);
ageeffects=coeffs(1:nAge);
workAges=(22:64)';
[tf,loc]=ismember(workAges,ageVals);
if ~all(tf)
    error('STY2004_PSIDDataWork: some working age 22-64 has no observations')
end
ae=ageeffects(loc);
P=[ones(size(workAges)),workAges,workAges.^2,workAges.^3];
cubic=P\ae;
PSID.workAges=workAges;
PSID.logmeanearn_ageeffects=ae; % raw age effects (any constant)
PSID.logmeanearn_smoothed=P*cubic; % cubic fit; the model uses exp of this, up to a constant
PSID.definitions='PSID SRC, waves 1969-1992; earnings=head+wife labor income+head&wife transfers (household, not per member); 21 overlapping 3-yr panels, base-year cross-sections; positive earnings, growth in [1/20,20]; same head 3 waves; y=log earnings demeaned in cohort-year cells; OLS y^2 on age+cohort dummies; shifted to E[y^2|42] at age 42';

fprintf('PSID: variance of log earnings (cohort-adjusted): age 25 %8.4f, age 42 %8.4f, age 60 %8.4f \n',PSID.varlogearn(PSID.ages==25),PSID.varlogearn(PSID.ages==42),PSID.varlogearn(PSID.ages==60))

end
