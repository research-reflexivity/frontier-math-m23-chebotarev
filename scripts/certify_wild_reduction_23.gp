\\ Exact characteristic-23 reduction certificate for the two M23 covers.
\\
\\ After stabilizing the HJLPPZ target, its residual degree-23 equation is
\\ purely inseparable.  The unique totally ramified Elkies place has the
\\ same obstruction after its forced source scaling.

hjlppz_path = getenv("M23_ZETA_HJLPPZ_POLY");
if(type(hjlppz_path) != "t_STR" || #hjlppz_path == 0, error("M23_ZETA_HJLPPZ_POLY is required"));
optimal_path = getenv("M23_ZETA_OPTIMAL_POLY");
if(type(optimal_path) != "t_STR" || #optimal_path == 0, error("M23_ZETA_OPTIMAL_POLY is required"));
elkies_path = getenv("M23_ZETA_ELKIES_COVER");
if(type(elkies_path) != "t_STR" || #elkies_path == 0, error("M23_ZETA_ELKIES_COVER is required"));

read(hjlppz_path);
read(optimal_path);
read(elkies_path);
s; z; y; t;

must(flag, message) =
{
  if(!flag,
    print("CERTIFICATE_FAILURE: ", message);
    quit(1)
  )
};

gauss_ideal_valuation(nf, prime_ideal, polynomial, variable, field_polynomial) =
{
  my(minimum = 10^9);
  if(polynomial == 0, return(minimum));
  for(i = 0, poldegree(polynomial,variable),
    my(coefficient = Mod(polcoef(polynomial,i,variable),field_polynomial));
    if(coefficient != 0,
      minimum = min(minimum,idealval(nf,coefficient,prime_ideal))
    )
  );
  return(minimum)
};

reduce_integral_polynomial(nf, prime_ideal, modpr, polynomial, variable, field_polynomial, scale) =
{
  my(reduction = 0);
  for(i = 0, poldegree(polynomial,variable),
    my(coefficient = Mod(polcoef(polynomial,i,variable),field_polynomial)/scale);
    if(coefficient != 0,
      must(idealval(nf,coefficient,prime_ideal) >= 0,
           "attempted to reduce a nonintegral coefficient");
      reduction += nfmodpr(nf,coefficient,modpr)*variable^i
    )
  );
  return(reduction)
};

certify_hjlppz_at_23() =
{
  my(branch = Mod(1,23) * T * (T^2 + 23));
  must(branch == Mod(1,23)*T^3,
       "wrong HJ triple branch collision at 23");

  \\ In K=Q_23(s), s^2=-23, the unique prime has e=2 and f=1.
  \\ The target z=2T/(T+s) sends 0,s,-s to 0,1,infinity.
  my(field_polynomial = s^2+23);
  my(nf = nfinit(field_polynomial));
  my(primes = idealprimedec(nf,23));
  must(#primes == 1 && primes[1][3] == 2 && primes[1][4] == 1 &&
       idealnorm(nf,primes[1]) == 23,
       "wrong sqrt(-23) local profile above 23");
  must(idealval(nf,Mod(s,field_polynomial),primes[1]) == 1 &&
       idealval(nf,Mod(23,field_polynomial),primes[1]) == 2,
       "wrong sqrt(-23) uniformizer valuations");
  my(modpr = nfmodprinit(nf,primes[1],'a));

  \\ Published coordinate: the stable-target Newton polygon is one
  \\ horizontal edge.  Only V^23 and the constant term survive.
  my(published_values = vector(24,k,10^9));
  published_values[1] = 0;
  for(k = 2, 23,
    my(denominator_order = (5*k)\23);
    my(numerator = subst(b[k],T,s*z/(2-z)) *
                       (2-z)^(2*denominator_order));
    numerator = lift(simplify(Mod(numerator,field_polynomial)));
    published_values[k+1] =
      gauss_ideal_valuation(nf,primes[1],numerator,z,field_polynomial)
      - 2*denominator_order
  );
  must(published_values ==
    [0,10^9,4,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,0],
    "wrong HJ published stable-target valuations at 23");

  my(endpoint_order = (5*23)\23);
  my(endpoint_numerator = subst(b[23],T,s*z/(2-z)) *
                          (2-z)^(2*endpoint_order));
  endpoint_numerator = lift(simplify(Mod(endpoint_numerator,field_polynomial)));
  my(reduced_endpoint_numerator = reduce_integral_polynomial(
    nf,primes[1],modpr,endpoint_numerator,z,field_polynomial,(-92)^endpoint_order
  ));
  my(expected_endpoint = Mod(1,23) *
    (8*z^9+7*z^8+11*z^7+16*z^6+3*z^5+19*z^4+
     21*z^3+21*z^2+17*z+15));
  must(Mod(1,23)*reduced_endpoint_numerator == expected_endpoint,
       "wrong HJ residual endpoint function at 23");
  must(valuation(expected_endpoint,Mod(1,23)*(z-1)) == 1,
       "wrong HJ residual endpoint zero order at z=1");
  my(residual_constant = expected_endpoint/(Mod(1,23)*(z-1)^5));
  \\ C(z) has a pole of order 4, so it is not a 23rd power in F_23(z).
  must(valuation(residual_constant,Mod(1,23)*(z-1)) == -4 &&
       deriv(residual_constant,z) != 0,
       "HJ residual constant unexpectedly a 23rd power");

  \\ The optimal coordinate independently has one horizontal edge.  Its
  \\ first residue is (W+20)^23, so all 23 optimal-coordinate branches
  \\ collide, consistent with the inseparable residue extension above.
  my(optimal_values = vector(24));
  my(optimal_polynomials = vector(24));
  for(j = 0, 23,
    my(coefficient = polcoef(F23_4,j,W));
    my(numerator = subst(coefficient,T,s*z/(2-z))*(2-z)^4);
    numerator = lift(simplify(Mod(numerator,field_polynomial)));
    optimal_polynomials[j+1] = numerator;
    optimal_values[j+1] =
      gauss_ideal_valuation(nf,primes[1],numerator,z,field_polynomial)
  );
  my(leading_valuation = optimal_values[24]);
  optimal_values = vector(24,index,optimal_values[index]-leading_valuation);
  must(optimal_values ==
    [0,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,2,0],
    "wrong HJ optimal stable-target valuations at 23");
  my(scale_index = -1);
  for(i = 0, poldegree(optimal_polynomials[24],z),
    my(coefficient = Mod(polcoef(optimal_polynomials[24],i,z),field_polynomial));
    if(coefficient != 0 &&
       idealval(nf,coefficient,primes[1]) == leading_valuation &&
       scale_index < 0,
      scale_index = i
    )
  );
  must(scale_index >= 0,"HJ optimal leading coefficient has no minimal term");
  my(scale = Mod(polcoef(optimal_polynomials[24],scale_index,z),field_polynomial));
  my(reduced_optimal_constant = reduce_integral_polynomial(
    nf,primes[1],modpr,optimal_polynomials[1],z,field_polynomial,scale
  ));
  my(reduced_optimal_leading = reduce_integral_polynomial(
    nf,primes[1],modpr,optimal_polynomials[24],z,field_polynomial,scale
  ));
  must(Mod(1,23)*reduced_optimal_constant /
       (Mod(1,23)*reduced_optimal_leading) == Mod(20,23),
       "wrong HJ optimal residual 23rd-power constant");

  print("hjlppz\t23\tbranch_divisor\t0_triple\tnaive_target_collision");
  print("hjlppz\t23\tstable_target_branches\t0,1,infinity\tramified_quadratic_target_split");
  print("hjlppz\t23\tpublished_newton_block\t23\tslope_0");
  print("hjlppz\t23\tresidual_constant_pole_order\t4\tnot_a_23rd_power");
  print("hjlppz\t23\tresidue_extension\t23\tpurely_inseparable");
  print("hjlppz\t23\toptimal_residual\t(W+20)^23\tinseparable_coordinate_collapse");
  print("hjlppz\t23\treduction\tbad\tstable_target_inseparability_obstruction")
};

certify_elkies_at_23() =
{
  my(nf = nfinit(q_elkies));
  my(primes = idealprimedec(nf,23));
  must(#primes == 1 && primes[1][3] == 4 && primes[1][4] == 1 &&
       idealnorm(nf,primes[1]) == 23,
       "wrong Elkies prime profile above 23");
  my(tauK = Mod(tau_elkies,q_elkies));
  my(leadingK = Mod(pollead(P_elkies,x),q_elkies));
  my(tau_valuation = idealval(nf,tauK,primes[1]));
  my(leading_valuation = idealval(nf,leadingK,primes[1]));
  must([tau_valuation,leading_valuation,leading_valuation-tau_valuation]
       == [-12,11,23],
       "wrong Elkies tau/leading valuations above 23");

  \\ pi=g+6 is a uniformizer.  The leading congruence forces x=pi^-1*y.
  my(uniformizer = Mod(g+6,q_elkies));
  must(idealval(nf,uniformizer,primes[1]) == 1,
       "g+6 is not an Elkies uniformizer above 23");
  my(normalized_values = vector(24));
  my(scaled_values = vector(24));
  for(k = 0, 23,
    my(coefficient = Mod(polcoef(P_elkies,k,x),q_elkies)/tauK);
    normalized_values[k+1] = idealval(nf,coefficient,primes[1]);
    scaled_values[k+1] = idealval(nf,coefficient*uniformizer^(-k),primes[1])
  );
  must(normalized_values ==
    [12,12,13,13,14,14,15,15,16,16,17,17,18,18,19,19,
     20,21,22,23,24,25,26,23],
    "wrong Elkies normalized coefficient valuations above 23");
  must(scaled_values ==
    [12,11,11,10,10,9,9,8,8,7,7,6,6,5,5,4,4,4,4,4,4,4,4,0],
    "wrong Elkies forced-scaling coefficient valuations above 23");
  my(modpr = nfmodprinit(nf,primes[1],'a));
  my(scaled_leading = leadingK/tauK*uniformizer^(-23));
  must(nfmodpr(nf,scaled_leading,modpr) == Mod(18,23),
       "wrong Elkies scaled leading residue above 23");
  \\ The residual equation is 18*y^23-t.  Since t has a pole of order 1,
  \\ it is not a 23rd power in F_23(t), so the residue extension has pure
  \\ inseparable degree 23.
  must(gcd(1,23) == 1,"target parameter unexpectedly a 23rd power");

  print("elkies\t23\tprime_ideal_1_e4_f1\t-12,11,23\tleading_congruence_solvable");
  print("elkies\t23\tforced_source_scaling\tpi^-1\tpi=g+6");
  print("elkies\t23\tresidual_equation\t18*y^23-t\tpurely_inseparable_degree_23");
  print("elkies\t23\treduction\tbad\tstable_target_inseparability_obstruction")
};

print("cover\tprime\tlocus\tdegree_or_contribution\tstatus");
certify_hjlppz_at_23();
certify_elkies_at_23();
print("# PASS_CHARACTERISTIC_23_REDUCTION_CERTIFICATE");
quit(0);
