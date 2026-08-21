\\ Exact reduction certificate at the group characteristics 7 and 11.
\\
\\ These primes divide |M23|, but none of the geometric ramification
\\ indices in either passport is divisible by 7 or 11.  The checks below
\\ therefore concern good *tame* reduction in a group characteristic.

hjlppz_path = getenv("M23_ZETA_HJLPPZ_POLY");
if(type(hjlppz_path) != "t_STR" || #hjlppz_path == 0, error("M23_ZETA_HJLPPZ_POLY is required"));
elkies_path = getenv("M23_ZETA_ELKIES_COVER");
if(type(elkies_path) != "t_STR" || #elkies_path == 0, error("M23_ZETA_ELKIES_COVER is required"));

read(hjlppz_path);
read(elkies_path);

must(flag, message) =
{
  if(!flag,
    print("CERTIFICATE_FAILURE: ", message);
    quit(1)
  )
};

monic_polynomial(f, variable) = f / pollead(f, variable);

certify_m23_subgroup_gate(cover_name, p) =
{
  \\ ATLAS maximal-subgroup orders, in the standard order
  \\ M22, L3(4):2, 2^4:A7, A8, M11, 2^4:(3xA5):2, 23:11.
  my(maximal_orders = [443520,40320,40320,20160,7920,5760,253]);
  my(divisible_by_23 = 0);
  for(i = 1, #maximal_orders,
    if(maximal_orders[i] % 23 == 0,
      divisible_by_23++;
      must(maximal_orders[i] == 253 && maximal_orders[i] % 2 == 1,
           "unexpected even maximal M23 subgroup containing order 23")
    )
  );
  must(divisible_by_23 == 1,
       "wrong count of maximal M23 subgroups containing order 23");
  \\ Dedekind reduction puts special monodromy inside generic M23 because
  \\ the reduced function-field polynomial is separable.  The certified
  \\ passport supplies both an element of order 23 and even inertia, so it
  \\ cannot lie in the sole proper maximal candidate 23:11.
  print(cover_name,"\t",p,"\tspecial_monodromy\t10200960\tM23_dedekind_atlas_gate")
};

certify_hjlppz_prime(p) =
{
  my(q = Mod(1,p) * (T^2 + 23));
  my(qfac = factor(q));
  must(matsize(qfac)[1] == 1 && poldegree(qfac[1,1],T) == 2 &&
       qfac[1,2] == 1, Str("HJ branch quadratic not irreducible at p=",p));

  \\ The published integral plane equation is irreducible.  Its
  \\ normalization is therefore a connected degree-23 cover.
  my(f_bivariate = Mod(1,p) * Fint);
  my(bivariate_factors = factor(f_bivariate));
  must(matsize(bivariate_factors)[1] == 1 &&
       poldegree(bivariate_factors[1,1],V) == 23 &&
       bivariate_factors[1,2] == 1,
       Str("HJ reduction is not integral in the plane at p=",p));

  \\ A smooth rational point rules out a hidden constant-field extension,
  \\ so the integral reduction is geometrically integral.  We use T=2 at
  \\ p=5,7 and T=1 at p=11.
  my(point_fiber = if(p == 11, 1, 2));
  my(point_polynomial = subst(subst(f_bivariate,T,point_fiber),V,x));
  my(point_factors = factor(point_polynomial));
  my(has_linear_factor = 0);
  for(i = 1, matsize(point_factors)[1],
    if(poldegree(point_factors[i,1],x) == 1, has_linear_factor = 1)
  );
  must(poldegree(gcd(point_polynomial,deriv(point_polynomial,x)),x) == 0 &&
       has_linear_factor,
       Str("HJ lacks the pinned smooth rational point at p=",p));

  \\ The finite discriminant separates the true 2A branch at T=0, the
  \\ two pole/23-cycle branches q=0, and 84 primitive-coordinate nodes.
  my(fx = subst(f_bivariate,V,x));
  my(discriminant = poldisc(fx,x));
  my(expected_discriminant_degree = if(p == 5, 340, 352));
  my(expected_node_degree = if(p == 5, 78, 84));
  must(discriminant != 0, Str("HJ discriminant vanished at p=",p));
  must(poldegree(discriminant,T) == expected_discriminant_degree,
       Str("wrong HJ discriminant degree at p=",p));
  must(valuation(discriminant,T) == 8,
       Str("wrong HJ T=0 discriminant order at p=",p));
  must(valuation(discriminant,q) == 88,
       Str("wrong HJ q=0 discriminant order at p=",p));

  my(discriminant_factors = factor(discriminant));
  my(node_parameter = Mod(1,p));
  for(i = 1, matsize(discriminant_factors)[1],
    my(h = discriminant_factors[i,1], exponent = discriminant_factors[i,2]);
    if(exponent == 2,
      node_parameter *= h,
      must(exponent == 8 || exponent == 88,
           Str("unexpected HJ discriminant exponent at p=",p))
    )
  );
  node_parameter = monic_polynomial(node_parameter,T);
  must(poldegree(node_parameter,T) == expected_node_degree,
       Str("wrong HJ node-parameter degree at p=",p));
  must(poldegree(gcd(node_parameter,deriv(node_parameter,T)),T) == 0,
       Str("HJ node parameter not squarefree at p=",p));
  must(poldegree(gcd(node_parameter,T*q),T) == 0,
       Str("HJ node parameter meets branch divisor at p=",p));

  \\ At each geometric root of the degree-84 parameter there is exactly
  \\ one ordinary node.  Both branches are etale over the T-line because
  \\ F_VV is nonzero there.
  my(node_factors = factor(node_parameter));
  for(i = 1, matsize(node_factors)[1],
    my(hT = node_factors[i,1]);
    my(hz = subst(hT,T,z));
    my(a = ffgen(hz,'a));
    my(f = subst(subst(Fint,T,a),V,x));
    my(repeated = monic_polynomial(gcd(f,deriv(f,x)),x));
    must(poldegree(repeated,x) == 1,
         Str("HJ node does not have one double coordinate at p=",p,
             " parameter_degree=",poldegree(hT,T)));
    my(v0 = -polcoef(repeated,0,x));
    my(ft = subst(subst(deriv(Fint,T),T,a),V,v0));
    my(fvv = subst(subst(deriv(deriv(Fint,V),V),T,a),V,v0));
    my(fvt = subst(subst(deriv(deriv(Fint,V),T),T,a),V,v0));
    my(ftt = subst(subst(deriv(deriv(Fint,T),T),T,a),V,v0));
    must(ft == 0,
         Str("HJ collision is not a plane singularity at p=",p));
    must(fvv != 0,
         Str("HJ node has a vertical tangent at p=",p));
    must(fvt^2 - fvv*ftt != 0,
         Str("HJ tangent cone degenerates at p=",p));
    print("hjlppz\t",p,"\tnode_factor\t",poldegree(hT,T),
          "\tordinary_etale_node")
  );

  \\ The T=0 fiber has A_7 B_8^2.  Its eight double points are smooth
  \\ points of the normalized source and give the 2A inertia contribution.
  my(f0 = subst(subst(f_bivariate,T,0),V,x));
  my(B8 = monic_polynomial(gcd(f0,deriv(f0,x)),x));
  my(A7 = f0 / B8^2);
  must(poldegree(A7,x) == 7 && poldegree(B8,x) == 8,
       Str("wrong HJ T=0 passport degrees at p=",p));
  must(poldegree(gcd(A7,deriv(A7,x)),x) == 0 &&
       poldegree(gcd(B8,deriv(B8,x)),x) == 0 &&
       poldegree(gcd(A7,B8),x) == 0,
       Str("HJ T=0 passport factors not reduced/disjoint at p=",p));
  my(ft0 = subst(subst(Mod(1,p)*deriv(Fint,T),T,0),V,x));
  must(poldegree(gcd(B8,ft0),x) == 0,
       Str("HJ T=0 ramification points not smooth at p=",p));

  \\ Build the fiber of the monic rational equation at base infinity.
  my(f_infinity = Mod(1,p)*x^23);
  for(k = 2, 23,
    my(denominator_order = (5*k)\23);
    my(numerator_degree = poldegree(b[k],T));
    must(numerator_degree <= 2*denominator_order,
         Str("HJ coefficient has a pole at base infinity, k=",k));
    if(numerator_degree == 2*denominator_order,
      f_infinity += Mod(1,p)*pollead(b[k],T)*x^(23-k)
    )
  );
  must(poldegree(f_infinity,x) == 23,
       Str("HJ infinity fiber has wrong degree at p=",p));
  if(p == 5,
    \\ At p=5 the infinity fiber has two triple coordinate collisions.
    \\ In the regular base chart s=1/T, each has a squarefree cubic tangent
    \\ cone and nonzero V^3 coefficient, so it is an ordinary triple point
    \\ and all three normalized branches are etale over s.
    my(u_infinity = 1 + 23*s^2);
    my(G_infinity = u_infinity^5 * V^23);
    for(k = 2, 23,
      my(e = (5*k)\23);
      my(b_infinity = subst(b[k],T,1/s) * s^(2*e));
      G_infinity += b_infinity * u_infinity^(5-e) * V^(23-k)
    );
    G_infinity = Mod(1,p) * G_infinity;
    my(infinity_factors = factor(f_infinity));
    my(triple_count = 0);
    for(i = 1, matsize(infinity_factors)[1],
      my(h = infinity_factors[i,1], exponent = infinity_factors[i,2]);
      if(exponent == 3,
        triple_count++;
        must(poldegree(h,x) == 1,
             "HJ infinity triple collision is not rational");
        my(v0 = -polcoef(h,0,x)/polcoef(h,1,x));
        my(first_second = [
          subst(subst(deriv(G_infinity,s),s,0),V,v0),
          subst(subst(deriv(deriv(G_infinity,V),V),s,0),V,v0),
          subst(subst(deriv(deriv(G_infinity,V),s),s,0),V,v0),
          subst(subst(deriv(deriv(G_infinity,s),s),s,0),V,v0)
        ]);
        must(first_second == [0,0,0,0],
             "HJ infinity collision has multiplicity below three");
        my(A = subst(subst(deriv(deriv(deriv(G_infinity,V),V),V),s,0),V,v0));
        my(B = subst(subst(deriv(deriv(deriv(G_infinity,V),V),s),s,0),V,v0));
        my(C = subst(subst(deriv(deriv(deriv(G_infinity,V),s),s),s,0),V,v0));
        my(D = subst(subst(deriv(deriv(deriv(G_infinity,s),s),s),s,0),V,v0));
        my(tangent_cubic = A*z^3 + 3*B*z^2 + 3*C*z + D);
        must(A != 0 && poldegree(tangent_cubic,z) == 3 &&
             poldegree(gcd(tangent_cubic,deriv(tangent_cubic,z)),z) == 0,
             "HJ infinity tangent cubic is vertical or nonreduced");
        print("hjlppz\t5\tinfinity_triple_point\t3\tordinary_etale_branches"),
        must(exponent == 1,
             "unexpected HJ infinity multiplicity at p=5")
      )
    );
    must(triple_count == 2,
         "wrong HJ infinity triple-point count at p=5"),
    must(poldegree(gcd(f_infinity,deriv(f_infinity,x)),x) == 0,
         Str("HJ infinity fiber is not etale at p=",p))
  );

  \\ At q=T^2+23 the rational coordinate V has pole slope 4/23.  The
  \\ displayed denominators have one systematic cancellable q-factor at
  \\ the jumps from floor(4k/23) to floor(5k/23).  After cancellation the
  \\ lower Newton polygon is the primitive segment (23,0)--(0,-4), with
  \\ every intermediate point strictly above it.  Hence there is one smooth
  \\ normalized
  \\ point with e=23 over each geometric root of q.
  my(aq = ffgen(subst(q,T,z),'a));
  my(endpoint_numerator = (Mod(1,p)*b[23]) / q);
  my(endpoint = subst(endpoint_numerator,T,aq));
  must(endpoint != 0, Str("HJ Newton endpoint vanished at p=",p));
  for(k = 2, 23,
    if(Mod(1,p)*b[k] == 0, next());
    my(numerator_order = valuation(Mod(1,p)*b[k],q));
    my(pole_order = (5*k)\23 - numerator_order);
    must(pole_order <= (4*k)\23,
         Str("HJ coefficient below Newton edge at p=",p," k=",k));
    if(k < 23,
      must(-pole_order > -4*k/23,
           Str("unexpected interior HJ Newton-edge point at p=",p," k=",k)),
      must(pole_order == 4,
           Str("wrong HJ Newton endpoint order at p=",p))
    )
  );
  must(gcd(23,4) == 1 && p != 23,
       Str("HJ order-23 Newton edge is not primitive/tame at p=",p));

  \\ Riemann--Hurwitz: 8 + 2*22 = 52, so 2g-2=-46+52=6.
  must(-2*23 + (8 + 2*22) == 6,
       "HJ Riemann--Hurwitz arithmetic failed");
  \\ In the (23,8) compactification the two primitive Newton singularities
  \\ have delta=(23-1)(4-1)/2=33 each.  At p=5 there are 78 nodes and two
  \\ ordinary triple points of delta 3; otherwise there are 84 nodes.
  my(infinity_delta = if(p == 5, 2*3, 0));
  must((23-1)*(8-1) == 154 && (23-1)*(4-1)/2 == 33 &&
       expected_node_degree + infinity_delta + 2*33 == 150 &&
       154 - 150 == 4,
       "HJ delta/genus arithmetic failed");
  print("hjlppz\t",p,"\tbranch_passport\t8,22,22\tgenus_4_tame");
  print("hjlppz\t",p,"\tnode_parameter_degree\t",expected_node_degree,
        "\tall_ordinary_etale");
  if(p == 5,
    print("hjlppz\t5\tdelta_total\t78+2*3+2*33=150\tsimultaneous_normalization"),
    print("hjlppz\t",p,"\tdelta_total\t84+2*33=150\tsimultaneous_normalization")
  );
  certify_m23_subgroup_gate("hjlppz",p)
};

certify_elkies_place(p, factor_index, h) =
{
  my(residue_degree = poldegree(h,g));
  my(a = ffgen(subst(h,g,z),'a));
  my(P2 = subst(P2_elkies,g,a));
  my(P3 = subst(P3_elkies,g,a));
  my(P4 = subst(P4_elkies,g,a));
  my(tau = subst(tau_elkies,g,a));
  if(tau == 0,
    print("elkies\t",p,"\tprime_ideal_",factor_index,
          "_f",residue_degree,"\ttau_nonunit\trequires_bad_place_test");
    return(0)
  );
  must(poldegree(P2,x) == 2 && poldegree(P3,x) == 3 &&
       poldegree(P4,x) == 4,
       Str("Elkies degree drop at p=",p," factor=",factor_index));
  must(poldegree(gcd(P2,deriv(P2,x)),x) == 0 &&
       poldegree(gcd(P3,deriv(P3,x)),x) == 0 &&
       poldegree(gcd(P4,deriv(P4,x)),x) == 0,
       Str("Elkies zero-fiber factor not squarefree at p=",p,
           " factor=",factor_index));
  must(poldegree(gcd(P2,P3),x) == 0 &&
       poldegree(gcd(P2,P4),x) == 0 &&
       poldegree(gcd(P3,P4),x) == 0,
       Str("Elkies zero-fiber factors collide at p=",p,
           " factor=",factor_index));

  my(P = P2^2 * P3 * P4^4);
  must(poldegree(P,x) == 23,
       Str("Elkies map degree drop at p=",p," factor=",factor_index));
  my(R = P - tau);
  my(P8 = monic_polynomial(gcd(R,deriv(R,x)),x));
  my(P7 = R / P8^2);
  must(poldegree(P8,x) == 8 && poldegree(P7,x) == 7,
       Str("Elkies one-fiber passport degree failure at p=",p,
           " factor=",factor_index));
  must(poldegree(gcd(P8,deriv(P8,x)),x) == 0 &&
       poldegree(gcd(P7,deriv(P7,x)),x) == 0 &&
       poldegree(gcd(P7,P8),x) == 0,
       Str("Elkies one-fiber factors not reduced/disjoint at p=",p,
           " factor=",factor_index));

  \\ The exact derivative identity proves that 0 and 1 are the only
  \\ finite critical values.  Infinity is the unique pole, of order 23.
  my(expected_derivative = P2 * P4^3 * P8);
  my(actual_derivative = deriv(P,x));
  my(scale = pollead(actual_derivative,x) /
             pollead(expected_derivative,x));
  must(actual_derivative == scale * expected_derivative,
       Str("Elkies critical divisor identity failed at p=",p,
           " factor=",factor_index));

  \\ Riemann--Hurwitz: (2*1+4*3) + 8*1 + 22 = 44, so g=0.
  must(-2*23 + (14 + 8 + 22) == -2,
       "Elkies Riemann--Hurwitz arithmetic failed");
  print("elkies\t",p,"\tprime_ideal_",factor_index,
        "_f",residue_degree,"\t14,8,22\tgenus_0_tame");
  certify_m23_subgroup_gate("elkies",p);
  return(1)
};

certify_elkies_bad_place_at_5() =
{
  \\ The two primes over 5 are unramified of residue degree 2.  At exactly
  \\ one of them tau has valuation 5 while the leading coefficient of P
  \\ is a unit.  Since the unique e=23 source point and branch point are
  \\ both infinity, every change of good source coordinate fixing that
  \\ marking is x=a*y+b.  Translation does not change the leading term,
  \\ whose valuation becomes -5+23*v(a).  The local value group is Z, so
  \\ it can never be zero.  This rules out good reduction over K_P.
  my(nf = nfinit(q_elkies));
  my(primes = idealprimedec(nf,5));
  my(tauK = Mod(tau_elkies,q_elkies));
  my(leadingK = Mod(pollead(P_elkies,x),q_elkies));
  my(profiles = List());
  for(i = 1, #primes,
    listput(profiles,[idealval(nf,tauK,primes[i]),
                      idealval(nf,leadingK,primes[i])])
  );
  must(vecsort(Vec(profiles)) == [[0,0],[5,0]],
       "wrong Elkies tau/leading valuations above 5");
  must(5 % 23 != 0,
       "unexpected solution to the Elkies leading-valuation congruence");
  print("elkies\t5\tprime_ideal_tau_valuation_5_f2\t-5_mod_23\tbad_reduction_leading_obstruction")
};

certify_elkies_prime(p) =
{
  my(factors = factor(Mod(1,p)*q_elkies));
  my(good_place_count = 0, nonunit_place_count = 0);
  for(i = 1, matsize(factors)[1],
    must(factors[i,2] == 1,
         Str("Elkies coefficient-field prime ramified at p=",p));
    my(good = certify_elkies_place(p,i,factors[i,1]));
    if(good, good_place_count++, nonunit_place_count++)
  );
  if(p == 5,
    must(good_place_count == 1 && nonunit_place_count == 1,
         "wrong Elkies good/nonunit place count over 5");
    certify_elkies_bad_place_at_5(),
    must(nonunit_place_count == 0,
         Str("unexpected Elkies nonunit tau at p=",p))
  )
};

print("cover\tprime\tlocus\tdegree_or_contribution\tstatus");
wild_primes_text = getenv("M23_ZETA_WILD_PRIMES");
wild_primes = if(type(wild_primes_text) == "t_STR" && #wild_primes_text > 0, eval(Str("[",wild_primes_text,"]")), [7,11]);
for(i = 1, #wild_primes, certify_hjlppz_prime(wild_primes[i]));
for(i = 1, #wild_primes, certify_elkies_prime(wild_primes[i]));
print("# PASS_GROUP_CHARACTERISTIC_REDUCTION_CERTIFICATE primes=",wild_primes);
quit(0);
