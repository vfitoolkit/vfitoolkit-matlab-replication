function PSIDTables=Olivetti2006_PSIDDataWork(psidJob,importedFile,psiddataload,psiddatatype,CPI,usesrconly,fulltimehours,delta,psi)
% Olivetti (2006) Tables A.2, A.1 and 1 from the PSID, waves 1970-1977 (the 1970s) and 1990-1997 (the 1990s).
%
% Inputs
%   psidJob       e.g. './Data/PSID/J367933': the PSID individual-level extract (family and individual files merged) with
%                 the variables of HandInputs/Olivetti2006_PSIDDataRequest.txt, in ImportPSIDdata format (.txt,
%                 _codebook.xml, _sps.txt, _formats_sps.txt)
%   importedFile  e.g. './Data/Olivetti2006_PSIDimported.mat': the imported variables (one row per individual)
%   psiddataload  1 = import the raw extract with ImportPSIDdata (slow, several GB) and save the imported variables to
%                 importedFile; 0 = load them from importedFile
%   psiddatatype  'randomize' (a randomized copy of the PSID with the shape of the data, for building and debugging the
%                 codes) or 'rawdata' (the PSID itself, for the final results); see ImportPSIDdata. importedFile must
%                 have the datatype in its name, and loading checks that the saved datatype is psiddatatype.
%   CPI          [year, CPI-U annual average] rows covering the income years 1969-1976 and 1989-1996
%   usesrconly    1 = keep only the SRC cross-section sample (1968 ID 1-2930), 0 = all samples
%   fulltimehours annual hours that define a full-time worker for Table 1 (the paper: 1500)
%   delta, psi    the fixed depreciation rate and exponent of the human capital production function (0.2, 0.4)
%
% Samples (Section 4.1 and Appendix A of the paper): heads and wives (the PSID has labor market data only for them in
% these waves) aged 20-60. Men are male heads; women are female heads and wives. Each wave reports the previous
% calendar year's annual hours and labor income; the hourly wage is labor income divided by annual hours, in 1992
% dollars (CPI-U). The 1970s samples pool waves 1970-1977, the 1990s waves 1990-1997.
%
% Table A.2: married heads and wives (marital status 1), by age group 20-29 ... 50-59: average annual hours per person
%   (zero for those who did not work) and the hours-weighted average hourly wage (weights f_i n_i / sum f_i n_i, i.e.
%   total earnings over total hours) of those who worked.
% Table A.1: summary statistics by decade, gender and working (positive hours and earnings) or not.
% Table 1: the Heckman-type two-step estimate of eqn (***) for full-time workers, by gender and decade:
%   first step, a bivariate probit of working in t and in t+1 on Z (constant, age, high school and more than high school
%   dummies, married, number of children under 18) with correlation rho, giving the two correction terms lambda1 and
%   lambda2 of Section 4.1; second step, least squares of ln w_{t+1} - ln w_t on n_t^psi, a_t n_t^psi, a_t^2 n_t^psi
%   (n in annual hours, a = age - 19), lambda1, lambda2, year dummies and a constant, for those who work full time in
%   both years. delta and psi are fixed (Table 1 uses 0.2 and 0.4).

nWaves=16;
waves=[1970:1977, 1990:1997];
decadewaves={1:8, 9:16};
decadenames={'1970s','1990s'};

% PSID variable names, waves 1970-1977 and 1990-1997 (from the PSID cross-year index, see the request file)
InterviewNumberNames={'ER30043','ER30067','ER30091','ER30117','ER30138','ER30160','ER30188','ER30217','ER30642','ER30689','ER30733','ER30806','ER33101','ER33201','ER33301','ER33401'};
SequenceNumberNames={'ER30044','ER30068','ER30092','ER30118','ER30139','ER30161','ER30189','ER30218','ER30643','ER30690','ER30734','ER30807','ER33102','ER33202','ER33302','ER33402'};
RelationToHeadNames={'ER30045','ER30069','ER30093','ER30119','ER30140','ER30162','ER30190','ER30219','ER30644','ER30691','ER30735','ER30808','ER33103','ER33203','ER33303','ER33403'};
GradesCompletedNames={'ER30052','ER30076','ER30100','ER30126','ER30147','ER30169','ER30197','ER30226','ER30657','ER30703','ER30748','ER30820','ER33115','ER33215','ER33315','ER33415'};
AgeOfHeadNames={'V1239','V1942','V2542','V3095','V3508','V3921','V4436','V5350','V18049','V19349','V20651','V22406','ER2007','ER5006','ER7006','ER10009'};
AgeOfWifeNames={'V1241','V1944','V2544','V3097','V3510','V3923','V4438','V5352','V18051','V19351','V20653','V22408','ER2009','ER5008','ER7008','ER10011'};
MaritalStatusNames={'V1365','V2072','V2670','V3181','V3598','V4053','V4603','V5650','V18916','V20216','V21522','V23336','ER4159A','ER6999A','ER9250A','ER12223A'};
ChildrenNames={'V1242','V1945','V2545','V3098','V3511','V3924','V4439','V5353','V18052','V19352','V20654','V22409','ER2010','ER5009','ER7009','ER10012'};
HeadHoursNames={'V1138','V1839','V2439','V3027','V3423','V3823','V4332','V5232','V17744','V19044','V20344','V21634','ER4096','ER6936','ER9187','ER12174'};
WifeHoursNames={'V1148','V1849','V2449','V3035','V3431','V3831','V4344','V5244','V17774','V19074','V20374','V21670','ER4107','ER6947','ER9198','ER12185'};
HeadLaborIncomeNames={'V1196','V1897','V2498','V3051','V3463','V3863','V5031','V5627','V18878','V20178','V21484','V23323','ER4140','ER6980','ER9231','ER12080'};
WifeLaborIncomeNames={'V1198','V1899','V2500','V3053','V3465','V3865','V4379','V5289','V17836','V19136','V20436','V23324','ER4144','ER6984','ER9235','ER12082'};

%% Import (psiddataload=1), or load the previously imported variables (psiddataload=0)
if psiddataload==1
    importoptions.datatype=psiddatatype;
    PSIDraw=ImportPSIDdata(psidJob,importoptions);
    datatype=PSIDraw.datatype;
    id1968=PSIDpanelmatrixfromVarNames(PSIDraw,{'ER30001'});
    personNumber=PSIDpanelmatrixfromVarNames(PSIDraw,{'ER30002'});
    Sex=PSIDpanelmatrixfromVarNames(PSIDraw,{'ER32000'});
    InterviewNumber=PSIDpanelmatrixfromVarNames(PSIDraw,InterviewNumberNames);
    SequenceNumber=PSIDpanelmatrixfromVarNames(PSIDraw,SequenceNumberNames);
    RelationToHead=PSIDpanelmatrixfromVarNames(PSIDraw,RelationToHeadNames);
    GradesCompleted=PSIDpanelmatrixfromVarNames(PSIDraw,GradesCompletedNames);
    AgeOfHead=PSIDpanelmatrixfromVarNames(PSIDraw,AgeOfHeadNames);
    AgeOfWife=PSIDpanelmatrixfromVarNames(PSIDraw,AgeOfWifeNames);
    MaritalStatus=PSIDpanelmatrixfromVarNames(PSIDraw,MaritalStatusNames);
    Children=PSIDpanelmatrixfromVarNames(PSIDraw,ChildrenNames);
    HeadHours=PSIDpanelmatrixfromVarNames(PSIDraw,HeadHoursNames);
    WifeHours=PSIDpanelmatrixfromVarNames(PSIDraw,WifeHoursNames);
    HeadLaborIncome=PSIDpanelmatrixfromVarNames(PSIDraw,HeadLaborIncomeNames);
    WifeLaborIncome=PSIDpanelmatrixfromVarNames(PSIDraw,WifeLaborIncomeNames);
    clear PSIDraw
    save(importedFile,'datatype','id1968','personNumber','Sex','InterviewNumber','SequenceNumber','RelationToHead','GradesCompleted','AgeOfHead','AgeOfWife', ...
        'MaritalStatus','Children','HeadHours','WifeHours','HeadLaborIncome','WifeLaborIncome')
else
    load(importedFile,'datatype','id1968','personNumber','Sex','InterviewNumber','SequenceNumber','RelationToHead','GradesCompleted','AgeOfHead','AgeOfWife', ...
        'MaritalStatus','Children','HeadHours','WifeHours','HeadLaborIncome','WifeLaborIncome')
end
if ~strcmp(datatype,psiddatatype)
    error('Olivetti2006_PSIDDataWork: %s holds %s data, but psiddatatype is %s',importedFile,datatype,psiddatatype)
end
fprintf('PSID datatype: %s \n',datatype)
nInd=length(id1968);

%% Heads and wives in each wave, and their own variables
% Relationship to head: 1 head, 2 wife in waves up to 1982; 10 head, 20 legal wife, 22 cohabiting 'wife' from 1983.
% In the family unit: sequence number 1-20 (the head is 1).
inFU=(SequenceNumber>=1) & (SequenceNumber<=20) & (InterviewNumber>0);
isHead=false(nInd,nWaves);
isWife=false(nInd,nWaves);
for kk=1:nWaves
    if waves(kk)<=1982
        isHead(:,kk)=inFU(:,kk) & (SequenceNumber(:,kk)==1) & (RelationToHead(:,kk)==1);
        isWife(:,kk)=inFU(:,kk) & (RelationToHead(:,kk)==2);
    else
        isHead(:,kk)=inFU(:,kk) & (SequenceNumber(:,kk)==1) & (RelationToHead(:,kk)==10);
        isWife(:,kk)=inFU(:,kk) & ismember(RelationToHead(:,kk),[20,22]);
    end
end
if usesrconly==1
    insample=(id1968>=1) & (id1968<=2930); % SRC cross-section sample
else
    insample=true(nInd,1);
end
isHead=isHead & insample;
isWife=isWife & insample;

% The person's own age, hours and labor income: the head's or the wife's variables of their family
Age=nan(nInd,nWaves); Hours=nan(nInd,nWaves); LaborIncome=nan(nInd,nWaves);
Age(isHead)=AgeOfHead(isHead); Hours(isHead)=HeadHours(isHead); LaborIncome(isHead)=HeadLaborIncome(isHead);
Age(isWife)=AgeOfWife(isWife); Hours(isWife)=WifeHours(isWife); LaborIncome(isWife)=WifeLaborIncome(isWife);
isHeadOrWife=isHead | isWife;
isHeadOrWife=isHeadOrWife & (Age>=20) & (Age<=60);
female=repmat(Sex==2,1,nWaves);

% Marital status (generated, cohabitors counted as married): 1 married, 2 never married, 3 widowed, 4 divorced,
% 5 separated. A wife is married.
Marital=nan(nInd,nWaves);
Marital(isHead)=MaritalStatus(isHead);
Marital(isWife)=1;
Marital(~ismember(Marital,1:5))=NaN;
Kids=Children; % children under 18 in the family unit

% Education from grades completed (1-17; 0, 98, 99 not known): less than high school <12, high school =12, more >12
Grades=GradesCompleted;
Grades(Grades<1 | Grades>17)=NaN;
% The individual-file grades completed is not reported for everyone in every wave, so a person's education in a decade
% is the highest grade they report in any wave of that decade
for dd=1:2
    cols=decadewaves{dd};
    Grades(:,cols)=repmat(max(Grades(:,cols),[],2,'omitnan'),1,numel(cols));
end
fprintf('\nShare of heads and wives aged 20-60 with grades completed known, by wave (after filling within decade): \n')
for kk=1:nWaves
    fprintf('%i: %5.3f (of %i) \n',waves(kk),mean(~isnan(Grades(isHeadOrWife(:,kk),kk))),sum(isHeadOrWife(:,kk)))
end
lessHS=double(Grades<12); HSonly=double(Grades==12); moreHS=double(Grades>12);
lessHS(isnan(Grades))=NaN; HSonly(isnan(Grades))=NaN; moreHS(isnan(Grades))=NaN;

% Real hourly wage, 1992 dollars: income year = wave - 1
cpi92=CPI(CPI(:,1)==1992,2);
deflator=zeros(1,nWaves);
for kk=1:nWaves
    deflator(kk)=cpi92/CPI(CPI(:,1)==waves(kk)-1,2);
end
Works=(Hours>0) & (LaborIncome>0);
Wage=nan(nInd,nWaves);
Wage(Works)=LaborIncome(Works)./Hours(Works);
Wage=Wage.*deflator;
RealEarnings=LaborIncome.*deflator;

%% Table A.2: married heads and wives, hours and wages by age group
agegroups=[20,29; 30,39; 40,49; 50,59];
TableA2.hoursm=zeros(4,2); TableA2.hoursf=zeros(4,2); TableA2.wagem=zeros(4,2); TableA2.wagef=zeros(4,2);
for dd=1:2
    cols=decadewaves{dd};
    for aa=1:4
        for gg=1:2 % 1 men, 2 women
            if gg==1
                sel=isHeadOrWife(:,cols) & ~female(:,cols);
            else
                sel=isHeadOrWife(:,cols) & female(:,cols);
            end
            sel=sel & (Marital(:,cols)==1) & (Age(:,cols)>=agegroups(aa,1)) & (Age(:,cols)<=agegroups(aa,2)) & ~isnan(Hours(:,cols));
            h=Hours(:,cols); e=RealEarnings(:,cols); w=Works(:,cols);
            meanhours=mean(h(sel));
            meanwage=sum(e(sel & w))/sum(h(sel & w)); % hours-weighted average wage
            if gg==1
                TableA2.hoursm(aa,dd)=meanhours; TableA2.wagem(aa,dd)=meanwage;
            else
                TableA2.hoursf(aa,dd)=meanhours; TableA2.wagef(aa,dd)=meanwage;
            end
        end
    end
end
fprintf('\nTable A.2 (PSID): average hours worked and wages by age, married samples \n')
fprintf('          Annual hours                         Hourly wage (1992 dollars) \n')
fprintf('          1970s            1990s               1970s           1990s \n')
fprintf('age       men     women    men     women       men    women    men    women \n')
for aa=1:4
    fprintf('%i-%i   %6.1f  %6.1f   %6.1f  %6.1f      %5.1f  %5.1f    %5.1f  %5.1f \n',agegroups(aa,1),agegroups(aa,2), ...
        TableA2.hoursm(aa,1),TableA2.hoursf(aa,1),TableA2.hoursm(aa,2),TableA2.hoursf(aa,2),TableA2.wagem(aa,1),TableA2.wagef(aa,1),TableA2.wagem(aa,2),TableA2.wagef(aa,2))
end

%% Table A.1: summary statistics by decade, working status and gender
% Columns: 1970s working women, men, non-working women, men; 1990s the same. Rows: mean (and standard deviation).
statnames={'age','married','single','widowed','divorced','separated','no. children < 18','less than HS','HS completed','more than HS','annual hours','ln(hourly wage)'};
TableA1.mean=nan(numel(statnames),8);
TableA1.sd=nan(numel(statnames),8);
TableA1.N=zeros(1,8);
cc=0;
for dd=1:2
    cols=decadewaves{dd};
    for ww=1:2 % 1 working, 2 non-working
        for gg=1:2 % 1 women, 2 men
            cc=cc+1;
            sel=isHeadOrWife(:,cols);
            if gg==1
                sel=sel & female(:,cols);
            else
                sel=sel & ~female(:,cols);
            end
            if ww==1
                sel=sel & Works(:,cols);
            else
                sel=sel & ~Works(:,cols);
            end
            m=Marital(:,cols); stats={Age(:,cols), double(m==1), double(m==2), double(m==3), double(m==4), double(m==5), Kids(:,cols), ...
                lessHS(:,cols), HSonly(:,cols), moreHS(:,cols), Hours(:,cols), log(Wage(:,cols))};
            for ss=1:numel(stats)
                if ss>=11 && ww==2
                    continue % hours and wages of the working only
                end
                v=stats{ss};
                if ss>=2 && ss<=6
                    v(isnan(m))=NaN;
                end
                v=v(sel);
                v=v(~isnan(v));
                TableA1.mean(ss,cc)=mean(v);
                TableA1.sd(ss,cc)=std(v);
            end
            TableA1.N(cc)=sum(sel(:));
        end
    end
end
fprintf('\nTable A.1 (PSID): summary statistics \n')
fprintf('                     1970s: working        non-working   |  1990s: working        non-working \n')
fprintf('                     women     men      women     men     |  women     men      women     men \n')
for ss=1:numel(statnames)
    fprintf('%-18s ',statnames{ss}); fprintf(' %7.3f ',TableA1.mean(ss,:)); fprintf('\n')
    fprintf('%-18s ',''); fprintf('(%7.3f)',TableA1.sd(ss,:)); fprintf('\n')
end
fprintf('%-18s ','N of observations'); fprintf(' %7i ',TableA1.N); fprintf('\n')

%% Table 1: human capital production function, by gender and decade
% Pairs of consecutive waves within a decade: the person is a head or wife aged 20-60 in both waves.
% Gauss-Legendre nodes and weights on [0,1] (20 points, Golub-Welsch) for the bivariate normal cdf,
% Phi2(x,y,r) = Phi(x)Phi(y) + int_0^r phi2(x,y,s) ds.
nGL=20;
bGL=0.5./sqrt(1-(2*(1:nGL-1)).^(-2));
[VGL,DGL]=eig(diag(bGL,1)+diag(bGL,-1));
xGL=(diag(DGL)+1)/2;
wGL=VGL(1,:)'.^2;
Phi=@(x) 0.5*erfc(-x/sqrt(2));
phi=@(x) exp(-x.^2/2)/sqrt(2*pi);

gendernames={'women','men'};
Table1.eta=nan(4,4); Table1.se=nan(4,4); Table1.N=zeros(1,4); Table1.rho=nan(1,4); % rows eta0,eta1,eta2,constant; columns 1970s women, men, 1990s women, men
Table1.chat=nan(1,4); Table1.chatsel=nan(1,4); % estimated yearly intercept of the law of motion (see below)
cc=0;
for dd=1:2
    cols=decadewaves{dd};
    for gg=1:2 % 1 women, 2 men
        cc=cc+1;
        % stack the consecutive-wave pairs
        Y=[]; Z1=[]; Z2=[]; chi1=[]; chi2=[]; nt=[]; at=[]; pairid=[]; full=[];
        for pp=1:numel(cols)-1
            k1=cols(pp); k2=cols(pp+1);
            sel=isHeadOrWife(:,k1) & isHeadOrWife(:,k2);
            if gg==1
                sel=sel & (Sex==2);
            else
                sel=sel & (Sex==1);
            end
            z1=[ones(nInd,1), Age(:,k1), HSonly(:,k1), moreHS(:,k1), double(Marital(:,k1)==1), Kids(:,k1)];
            z2=[ones(nInd,1), Age(:,k2), HSonly(:,k2), moreHS(:,k2), double(Marital(:,k2)==1), Kids(:,k2)];
            sel=sel & all(~isnan(z1),2) & all(~isnan(z2),2);
            Z1=[Z1; z1(sel,:)]; %#ok<AGROW>
            Z2=[Z2; z2(sel,:)]; %#ok<AGROW>
            chi1=[chi1; Works(sel,k1)]; %#ok<AGROW>
            chi2=[chi2; Works(sel,k2)]; %#ok<AGROW>
            Y=[Y; log(Wage(sel,k2))-log(Wage(sel,k1))]; %#ok<AGROW>
            nt=[nt; Hours(sel,k1)]; %#ok<AGROW>
            at=[at; Age(sel,k1)-19]; %#ok<AGROW>
            pairid=[pairid; pp*ones(sum(sel),1)]; %#ok<AGROW>
            full=[full; (Hours(sel,k1)>=fulltimehours) & (Hours(sel,k2)>=fulltimehours)]; %#ok<AGROW>
        end
        nZ=size(Z1,2);
        fprintf('Table 1, %s %s: wave-pairs with complete Z, and of those full-time workers in both waves, by pair: \n',decadenames{dd},gendernames{gg})
        for pp=1:numel(cols)-1
            fprintf('  %i-%i: %6i %6i \n',waves(cols(pp)),waves(cols(pp+1)),sum(pairid==pp),sum(pairid==pp & chi1 & chi2 & full))
        end

        % First step: bivariate probit. Starting values from the two univariate probits (iteratively reweighted
        % least squares), rho from 0.5.
        gstart=zeros(nZ,2);
        for ee=1:2
            if ee==1
                Z=Z1; c=chi1;
            else
                Z=Z2; c=chi2;
            end
            g=zeros(nZ,1);
            for it=1:50
                xb=Z*g;
                P=min(max(Phi(xb),1e-10),1-1e-10);
                f=phi(xb);
                W=f.^2./(P.*(1-P));
                zz=xb+(c-P)./f;
                gnew=(Z'*(W.*Z))\(Z'*(W.*zz));
                if max(abs(gnew-g))<1e-8
                    g=gnew;
                    break
                end
                g=gnew;
            end
            gstart(:,ee)=g;
        end
        q1=2*chi1-1; q2=2*chi2-1;
        % negative log likelihood in [gamma_t; gamma_t+1; atanh(rho)]
        negll=@(th) -sum(log(max( Phi(q1.*(Z1*th(1:nZ))).*Phi(q2.*(Z2*th(nZ+1:2*nZ))) ...
            + (q1.*q2.*tanh(th(end))).*(exp(-( (q1.*(Z1*th(1:nZ))).^2 - 2*(q1.*q2.*tanh(th(end))*xGL').*(q1.*(Z1*th(1:nZ))).*(q2.*(Z2*th(nZ+1:2*nZ))) + (q2.*(Z2*th(nZ+1:2*nZ))).^2 )./(2*(1-(q1.*q2.*tanh(th(end))*xGL').^2))) ...
              ./(2*pi*sqrt(1-(q1.*q2.*tanh(th(end))*xGL').^2)))*wGL , 1e-300)));
        th0=[gstart(:,1); gstart(:,2); atanh(0.5)];
        th=fminunc(negll,th0,optimoptions('fminunc','Algorithm','quasi-newton','MaxFunctionEvaluations',20000,'MaxIterations',2000, ...
            'OptimalityTolerance',1e-7,'StepTolerance',1e-10,'Display','off'));
        g1=th(1:nZ); g2=th(nZ+1:2*nZ); rho=tanh(th(end));
        Table1.rho(cc)=rho;

        % Correction terms (Section 4.1), at the estimates
        x1=Z1*g1; x2=Z2*g2;
        Phi2=Phi(x1).*Phi(x2)+rho*(exp(-(x1.^2-2*(rho*xGL').*x1.*x2+x2.^2)./(2*(1-(rho*xGL').^2)))./(2*pi*sqrt(1-(rho*xGL').^2)))*wGL;
        lambda1=phi(x1).*Phi((x2-rho*x1)/sqrt(1-rho^2))./Phi2;
        lambda2=phi(x2).*Phi((x1-rho*x2)/sqrt(1-rho^2))./Phi2;

        % Second step: least squares on full-time workers in both waves
        sel2=chi1 & chi2 & full & ~isnan(Y);
        npsi=nt(sel2).^psi;
        D=zeros(sum(sel2),numel(cols)-2); % pair (year) dummies, the first pair omitted
        pid=pairid(sel2);
        for pp=2:numel(cols)-1
            D(:,pp-1)=(pid==pp);
        end
        X=[npsi, at(sel2).*npsi, at(sel2).^2.*npsi, ones(sum(sel2),1), lambda1(sel2), lambda2(sel2), D];
        b=X\Y(sel2);
        res=Y(sel2)-X*b;
        s2=(res'*res)/(size(X,1)-size(X,2));
        se=sqrt(diag(s2*inv(X'*X))); %#ok<MINV>
        Table1.eta(:,cc)=b(1:4);
        Table1.se(:,cc)=se(1:4);
        Table1.N(cc)=size(X,1);
        % The intercept of the estimated law of motion (human capital reading 4 of the model): the constant plus the
        % average of the year (wave-pair) effects, the omitted first pair counting as zero, so that average price
        % growth over the decade is zero; this replaces ln(1-delta), which the regression does not identify (it only
        % enters the constant). The selection correction terms are left out (they are the bias from selection, not
        % part of the law of motion); chatsel adds their mean contribution in the estimation sample, for comparison.
        Table1.chat(cc)=b(4)+mean([0; b(7:end)]);
        Table1.chatsel(cc)=Table1.chat(cc)+mean(lambda1(sel2))*b(5)+mean(lambda2(sel2))*b(6);
    end
end
Table1.delta=delta; Table1.psi=psi;
fprintf('\nTable 1 (PSID): estimates of the human capital production function (delta=%4.2f, psi=%4.2f fixed; full-time: %i+ hours in both years) \n',delta,psi,fulltimehours)
fprintf('              1970s women      1970s men        1990s women      1990s men \n')
rownames={'eta0','eta1','eta2','constant'};
for rr=1:4
    fprintf('%-10s ',rownames{rr}); fprintf('  %12.4e  ',Table1.eta(rr,:)); fprintf('\n')
    fprintf('%-10s ',''); fprintf(' (%12.4e) ',Table1.se(rr,:)); fprintf('\n')
end
fprintf('%-10s ','rho'); fprintf('  %12.4f  ',Table1.rho); fprintf('\n')
fprintf('%-10s ','chat'); fprintf('  %12.4f  ',Table1.chat); fprintf('\n')
fprintf('%-10s ','chatsel'); fprintf('  %12.4f  ',Table1.chatsel); fprintf('\n')
fprintf('(chat: estimated yearly intercept of the law of motion, the constant plus the average year effect; ln(1-delta)=%6.4f. chatsel adds the mean selection correction) \n',log(1-delta))
fprintf('%-10s ','N'); fprintf('  %12i  ',Table1.N); fprintf('\n')
fprintf('(standard errors are conventional least squares ones, not corrected for the estimated correction terms) \n')

PSIDTables.TableA2=TableA2;
PSIDTables.TableA1=TableA1;
PSIDTables.TableA1statnames=statnames;
PSIDTables.Table1=Table1;
PSIDTables.decadenames=decadenames;
PSIDTables.datatype=datatype;
PSIDTables.usesrconly=usesrconly;
PSIDTables.fulltimehours=fulltimehours;

end
