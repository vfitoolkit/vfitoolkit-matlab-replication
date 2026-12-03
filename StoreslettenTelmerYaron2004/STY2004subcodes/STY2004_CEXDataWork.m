function CEX=STY2004_CEXDataWork(cexRawDir)
% Consumption data for STY2004 Figures 1, 2, 4 and 5: age profiles of the cross-sectional variance of log
% consumption, net of cohort effects, from the CEX interview survey 1980-1990.
%
% STY2004 take their consumption data directly from Deaton & Paxson (1994): CEX 1980-1990, "nonmedical and
% nondurable expenditures on goods and services by urban U.S. households", the household being the unit.
% We rebuild that from the BLS PUMD interview files (FMLI, family level, one record per quarterly
% interview) in the shared archive Matlab_Codes/DataSets/CEX/.
%   - Years: interview files 1980-81 and 1984-90 (BLS never released 1982-83, which is also why
%     Deaton-Paxson's 1980-90 sample has a gap).
%   - Unit: one quarterly interview of a consumer unit (CU) = one observation; consumption is the
%     3-month expenditure the interview reports. Deaton-Paxson also work with the quarterly interview data.
%     Variances of log consumption are unaffected by the 3-month (rather than annual) scale.
%   - Consumption: nondurable goods and services excluding health, housing and durables. The FMLI summary
%     categories food, alcoholic beverages, tobacco, personal care, fuels/utilities/public services,
%     household operations, public transportation, gasoline and motor oil, apparel, education, reading and
%     miscellaneous (the Krueger-Perri (2006) nondurables, as in Kaplan2012, less health), plus entertainment
%     and vehicle running costs (transportation less vehicle purchases, gasoline and public transportation:
%     finance charges, maintenance and repairs, insurance, rentals). The Krueger-Perri set alone gives a rise
%     in the variance of log consumption from 27 to 64 of 0.18, against roughly 0.3 in STY2004/Deaton-Paxson;
%     adding entertainment and vehicle running costs gives 0.26 and matches STY2004's Fig 1 levels at 25 and
%     42 (checked 2026-11-30; Deaton-Paxson's exact method on the Krueger-Perri set gives the same 0.17, so
%     the gap is the definition, not the method). In the 1980-81 and 1990 files a category is
%     <CAT>PQ+<CAT>CQ (previous- and current-quarter parts of the 3-month window), in the 1984-89 files the
%     Z-prefixed 3-month total (vehicle purchases: VEHICL, resp. ZCARTRKN+ZCARTRKU+ZOTHRVEH).
%   - Sample: urban CUs (BLS_URBN==1), reference person aged 20-80, positive consumption.
%   - Age, cohort: age of the reference person; cohort = interview year minus age (birth year).
%   - Education (Figure 2): EDUC_REF, pre-1996 coding (1 elementary, 2 some high school, 3 high school
%     graduate, 4 some college, 5 college graduate, 6 more than college, 7 never attended; 0 also never
%     attended). Groups: no high school = {0,1,2,7}, high school = {3,4}, college = {5,6}.
%
% Age profile (STY2004 Appendix A.2, following Deaton-Paxson): y = log consumption demeaned within each
% (cohort, year) cell. OLS of y^2 on a full set of age dummies and cohort dummies (one cohort dropped),
% unweighted, which is eqns (A.2)-(A.3). The age coefficients b_h are then shifted so that b_42 equals
% m=E[y^2|age 42], eqns (A.4)-(A.5). Cell variances are invariant to the price level, so no deflator is
% needed (every cell is a single calendar year).
%
% Output CEX: .ages, .varlogc (all CUs, ages 20-80), .varlogc_educ (3 columns: no HS, HS, college),
% .nobs, .nobs_educ, .definitions (string).

stems_pq={'FOOD','ALCBEV','TOBACC','PERSCA','UTIL','HOUSOP','PUBTRA','GASMO','APPAR','EDUCA','READ','MISC'};
stems_z={'ZFOODTOT','ZALCBEVS','ZTOBACCO','ZPERCARE','ZUTILSPS','ZHOUSEOP','ZPUBTRAN','ZGASMOTO','ZAPPAREL','ZEDUCATN','ZREADING','ZMISCELS'};
pqVars=[strcat(stems_pq,'PQ'), strcat(stems_pq,'CQ')];
coreVars={'NEWID','AGE_REF','BLS_URBN','EDUC_REF','QINTRVYR','QINTRVMO'};
extraVars_pq={'ENTERTPQ','ENTERTCQ','TRANSPQ','TRANSCQ','VEHICLPQ','VEHICLCQ'};
extraVars_z={'ZENTRMNT','ZTRANPRT','ZCARTRKN','ZCARTRKU','ZOTHRVEH'};

yearFolders=[80,81,84,85,86,87,88,89,90];

% Collect the fmli files: each quarter file once (fmli811 ships in both intrvw80/ and intrvw81/), and only
% interview years 1980-81 and 1984-90
fileList={};
fileNames={};
for yy=1:length(yearFolders)
    dd=dir(fullfile(cexRawDir,sprintf('intrvw%02i',yearFolders(yy)),'fmli*.csv'));
    for ff=1:length(dd)
        fyear=str2double(dd(ff).name(5:6));
        if ismember(fyear,yearFolders) && ~ismember(dd(ff).name,fileNames)
            fileList{end+1}=fullfile(dd(ff).folder,dd(ff).name); %#ok<AGROW>
            fileNames{end+1}=dd(ff).name; %#ok<AGROW>
        end
    end
end
fprintf('CEX: %i quarterly FMLI files (interview years 1980-81, 1984-90) \n',length(fileList))

age=[]; urban=[]; educ=[]; year=[]; cons=[];
for ff=1:length(fileList)
    opts=detectImportOptions(fileList{ff});
    wanted=[coreVars, pqVars, stems_z, extraVars_pq, extraVars_z];
    opts.SelectedVariableNames=intersect(wanted,opts.VariableNames,'stable');
    opts=setvartype(opts,opts.SelectedVariableNames,'double');
    T=readtable(fileList{ff},opts);
    if ismember('FOODPQ',T.Properties.VariableNames)
        C=zeros(height(T),1);
        anyPresent=false(height(T),1);
        for vv=1:length(pqVars)
            if ismember(pqVars{vv},T.Properties.VariableNames)
                x=T.(pqVars{vv});
                anyPresent=anyPresent | ~isnan(x);
                x(isnan(x))=0;
                C=C+x;
            end
        end
    else
        C=zeros(height(T),1);
        anyPresent=false(height(T),1);
        for vv=1:length(stems_z)
            x=T.(stems_z{vv});
            anyPresent=anyPresent | ~isnan(x);
            x(isnan(x))=0;
            C=C+x;
        end
    end
    % Entertainment and vehicle running costs (transportation less vehicle purchases, gasoline, public transport)
    if ismember('FOODPQ',T.Properties.VariableNames)
        entert=sum([T.ENTERTPQ,T.ENTERTCQ],2,'omitnan');
        trans=sum([T.TRANSPQ,T.TRANSCQ],2,'omitnan');
        vehpur=sum([T.VEHICLPQ,T.VEHICLCQ],2,'omitnan');
        gasmo=sum([T.GASMOPQ,T.GASMOCQ],2,'omitnan');
        pubtra=sum([T.PUBTRAPQ,T.PUBTRACQ],2,'omitnan');
    else
        entert=sum(T.ZENTRMNT,2,'omitnan');
        trans=sum(T.ZTRANPRT,2,'omitnan');
        vehpur=sum([T.ZCARTRKN,T.ZCARTRKU,T.ZOTHRVEH],2,'omitnan');
        gasmo=sum(T.ZGASMOTO,2,'omitnan');
        pubtra=sum(T.ZPUBTRAN,2,'omitnan');
    end
    C=C+entert+(trans-vehpur-gasmo-pubtra);
    C(~anyPresent)=NaN;
    qyr=T.QINTRVYR;
    qyr(qyr<100)=qyr(qyr<100)+1900;
    age=[age; T.AGE_REF]; %#ok<AGROW>
    urban=[urban; T.BLS_URBN]; %#ok<AGROW>
    educ=[educ; T.EDUC_REF]; %#ok<AGROW>
    year=[year; qyr]; %#ok<AGROW>
    cons=[cons; C]; %#ok<AGROW>
end
fprintf('CEX: %i interview records read \n',length(cons))

keep=(urban==1) & (age>=20) & (age<=80) & (cons>0) & ~isnan(year);
fprintf('CEX: %i records after urban, age 20-80, positive consumption \n',nnz(keep))
age=age(keep); educ=educ(keep); year=year(keep); logc=log(cons(keep));
cohort=year-age;
educgroup=nan(size(educ));
educgroup(ismember(educ,[0,1,2,7]))=1;
educgroup(ismember(educ,[3,4]))=2;
educgroup(ismember(educ,[5,6]))=3;

CEX.ages=(20:80)';
CEX.varlogc=nan(length(CEX.ages),1);
CEX.varlogc_educ=nan(length(CEX.ages),3);
CEX.nobs=zeros(length(CEX.ages),1);
CEX.nobs_educ=zeros(length(CEX.ages),3);

% gg=0 is all CUs, gg=1,2,3 the education groups
for gg=0:3
    if gg==0
        sel=true(size(logc));
    else
        sel=(educgroup==gg);
    end
    y=logc(sel); h=age(sel); c=cohort(sel); t=year(sel);
    % demean within (cohort,year) cells
    [~,~,cellid]=unique([c,t],'rows');
    cellmean=accumarray(cellid,y)./accumarray(cellid,1);
    y=y-cellmean(cellid);
    ysq=y.^2;
    % OLS of y^2 on age dummies (all) and cohort dummies (first dropped)
    [ageVals,~,ageid]=unique(h);
    [~,~,cohid]=unique(c);
    nAge=length(ageVals); nCoh=max(cohid);
    X=[sparse(1:length(ysq),ageid,1,length(ysq),nAge), sparse(1:length(ysq),cohid,1,length(ysq),nCoh)];
    X=X(:,[1:nAge,nAge+2:nAge+nCoh]);
    coeffs=(X'*X)\(X'*ysq);
    b=coeffs(1:nAge);
    % scaling, eqns (A.4)-(A.5)
    m=mean(ysq(h==42));
    b=b+(m-b(ageVals==42));
    [tf,loc]=ismember(CEX.ages,ageVals);
    nobs=accumarray(ageid,1);
    if gg==0
        CEX.varlogc(tf)=b(loc(tf));
        CEX.nobs(tf)=nobs(loc(tf));
    else
        CEX.varlogc_educ(tf,gg)=b(loc(tf));
        CEX.nobs_educ(tf,gg)=nobs(loc(tf));
    end
end

CEX.definitions='CEX PUMD FMLI 1980-81,1984-90; urban; ref person age 20-80; quarterly nondurable goods and services excl health, housing, durables (KP2006 categories less health, plus entertainment and vehicle running costs); y=log c demeaned in cohort-year cells; OLS y^2 on age+cohort dummies; age effects shifted to E[y^2|42] at age 42';

fprintf('CEX: variance of log consumption (cohort-adjusted): age 25 %8.4f, age 42 %8.4f, age 60 %8.4f \n',CEX.varlogc(CEX.ages==25),CEX.varlogc(CEX.ages==42),CEX.varlogc(CEX.ages==60))

end
