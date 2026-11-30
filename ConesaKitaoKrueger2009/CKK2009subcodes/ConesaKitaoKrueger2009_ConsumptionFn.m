function c=ConesaKitaoKrueger2009_ConsumptionFn(l,aprime,a,z,r,w,tau_k,tau_ss,ybar,tau_c,SS,epsilon_j,alpha_i,I_j,Tr_beq,tau_kappa0,tau_kappa1,taxdeduction,taxsystem)
% taxdeduction is the deduction d of the Gouveia-Strauss tax, T(y)=tau_kappa0*(y-(y^(-tau_kappa1)+d^(-tau_kappa1))^(-1/tau_kappa1)), so
% CKK2009's kappa2=d^(-tau_kappa1). d (not kappa2) is the general eqm price balancing the budget: kappa2 runs from ~2 at the benchmark
% (kappa1=0.768) to ~1.5e4 at kappa1~6, while d stays O(0.1-0.4); see the LaTeX appendix.
% Same budget constraint as ConesaKitaoKrueger2009_ReturnFn (see comments there)

y_pretaxlabor=w*epsilon_j*alpha_i*z*l*I_j; % earnl0
socialsecuritytax=tau_ss*min(y_pretaxlabor,ybar); % employee+employer halves
y_taxablelabor=y_pretaxlabor-0.5*socialsecuritytax; % earnl (employer half is not taxable income)
y_capitalincome=r*(a+Tr_beq); % earncap

incometax=0;
if taxsystem==1
    y_taxable=y_taxablelabor+y_capitalincome;
else
    y_taxable=y_taxablelabor;
end
if y_taxable>0
    % Incorporates the extension of Fehr & Kindermann (2015) to allow tau_kappa1=0 or infinity
    if tau_kappa1==0
        incometax=tau_kappa0*y_taxable;
    elseif tau_kappa1==Inf
        incometax=tau_kappa0*max(y_taxable-taxdeduction,0);
    else
        incometax=tau_kappa0*(y_taxable - (y_taxable^(-tau_kappa1) + taxdeduction^(-tau_kappa1))^(-1/tau_kappa1));
    end
end
if taxsystem==2
    incometax=incometax+tau_k*y_capitalincome;
end

socialsecuritybenefit=SS*(1-I_j);

c=(y_pretaxlabor-socialsecuritytax+(1+r)*(a+Tr_beq)-incometax+socialsecuritybenefit-aprime)/(1+tau_c);

end
