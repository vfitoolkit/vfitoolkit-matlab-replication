function W=CKK2009_WelfareFromPolicy(CEV,Policy,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,PTypeDistParamNames,vfoptions)
% Welfare (CKK2009 eqn 26: expected lifetime utility at birth, zero assets, middle z, averaged over the two permanent
% types) of following Policy at the prices/taxes in Params, with consumption scaled by (1+CEV). Used for Table 3 (footnote 18).

Params.CEV=CEV;

V=ValueFnFromPolicy_FHorz_PType(Policy,n_d,n_a,n_z,N_j,N_i,d_grid,a_grid,z_grid,pi_z,ReturnFn,Params,DiscountFactorParamNames,vfoptions);

W=gather(sum(Params.(PTypeDistParamNames{1}).*[V.ptype001(1,1+floor(n_z/2),1); V.ptype002(1,1+floor(n_z/2),1)]));

end
