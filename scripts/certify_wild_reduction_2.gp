\\ Exact characteristic-2 reduction certificate for the two M23 covers.
\\
\\ HJLPPZ first requires the stable three-point target coordinate because
\\ the two order-23 branch sections collide in the published T-coordinate.
\\ In that stable coordinate, two independent primitive source functions
\\ give the same three Gauss blocks through exact Newton polygons.  Elkies
\\ is handled prime ideal by prime ideal using maximal-order valuations.

hjlppz_path = getenv("M23_ZETA_HJLPPZ_POLY");
if(type(hjlppz_path) != "t_STR" || #hjlppz_path == 0, error("M23_ZETA_HJLPPZ_POLY is required"));
optimal_path = getenv("M23_ZETA_OPTIMAL_POLY");
if(type(optimal_path) != "t_STR" || #optimal_path == 0, error("M23_ZETA_OPTIMAL_POLY is required"));
elkies_path = getenv("M23_ZETA_ELKIES_COVER");
if(type(elkies_path) != "t_STR" || #elkies_path == 0, error("M23_ZETA_ELKIES_COVER is required"));

read(hjlppz_path);
read(optimal_path);
read(elkies_path);
s; z;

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

certify_published_newton_hull(values) =
{
  \\ values[k+1] is the Gauss valuation of the V^(23-k) coefficient.
  \\ The lower hull in increasing V-exponent order has vertices
  \\ (0,10),(3,4),(7,0),(23,0), hence slopes -2,-1,0 and lengths 3,4,16.
  must(values[24] == 10 && values[21] == 4 &&
       values[17] == 0 && values[1] == 0,
       "wrong HJ published Newton vertices at 2");
  for(k = 0, 23,
    if(values[k+1] == 10^9, next());
    my(x_coordinate = 23-k, y_coordinate = values[k+1]);
    if(x_coordinate <= 3,
      must(y_coordinate >= 10-2*x_coordinate,
           "HJ published point below first Newton edge"),
      if(x_coordinate <= 7,
        must(y_coordinate >= 7-x_coordinate,
             "HJ published point below second Newton edge"),
        must(y_coordinate >= 0,
             "HJ published point below horizontal Newton edge")
      )
    )
  )
};

certify_optimal_newton_hull(values) =
{
  \\ values[j+1] is the normalized Gauss valuation of the W^j coefficient.
  \\ The lower hull has vertices (0,51),(3,44),(19,8),(23,0), hence
  \\ slopes -7/3,-9/4,-2 and lengths 3,16,4.
  must(values[1] == 51 && values[4] == 44 &&
       values[20] == 8 && values[24] == 0,
       "wrong HJ optimal Newton vertices at 2");
  for(j = 0, 23,
    my(y_coordinate = values[j+1]);
    if(j <= 3,
      must(3*y_coordinate >= 153-7*j,
           "HJ optimal point below first Newton edge"),
      if(j <= 19,
        must(4*y_coordinate >= 203-9*j,
             "HJ optimal point below second Newton edge"),
        must(y_coordinate >= 46-2*j,
             "HJ optimal point below third Newton edge")
      )
    )
  )
};

certify_hjlppz_at_2() =
{
  my(branch = Mod(1,2) * T * (T^2 + 23));
  must(branch == Mod(1,2)*T*(T+1)^2,
       "wrong HJ branch collision at 2");

  \\ The naive target reduction records the collision but is not by itself
  \\ a good-reduction obstruction.
  my(published_naive = Mod(1,2) * Fint);
  my(naive_factors = factor(published_naive));
  must(matsize(naive_factors)[1] == 3,
       "wrong naive HJ factor count at 2");
  must(published_naive == Mod(1,2)*(T+1)^8*V^7*(V^2+V+1)^8,
       "wrong naive HJ factorization at 2");

  \\ Over Q_2, sqrt(-23) exists.  We certify this using the two degree-one
  \\ primes over 2 of Q(s), s^2=-23.  The target coordinate
  \\ z=2T/(T+s) sends T=0,s,-s to z=0,1,infinity.
  my(field_polynomial = s^2+23);
  my(nf = nfinit(field_polynomial));
  my(primes = idealprimedec(nf,2));
  must(#primes == 2,
       "sqrt(-23) does not have two Q_2 embeddings");
  for(place = 1, #primes,
    must(primes[place][3] == 1 && primes[place][4] == 1,
         "sqrt(-23) place above 2 is not degree one and unramified");
    must(vecsort([idealval(nf,Mod(s-1,field_polynomial),primes[place]),
                  idealval(nf,Mod(s+1,field_polynomial),primes[place])]) == [1,2],
         "wrong 2-adic separation of sqrt(-23) embeddings");

    my(published_values = vector(24,k,10^9));
    published_values[1] = 0;
    for(k = 2, 23,
      my(denominator_order = (5*k)\23);
      my(numerator = subst(b[k],T,s*z/(2-z)) *
                         (2-z)^(2*denominator_order));
      numerator = lift(simplify(Mod(numerator,field_polynomial)));
      published_values[k+1] =
        gauss_ideal_valuation(nf,primes[place],numerator,z,field_polynomial)
        - 2*denominator_order
    );
    must(published_values ==
      [0,10^9,2,6,1,3,5,3,0,4,3,3,1,4,2,3,0,3,3,4,4,6,8,10],
      "wrong HJ published stable-target coefficient valuations at 2");
    certify_published_newton_hull(published_values);

    my(optimal_values = vector(24));
    for(j = 0, 23,
      my(coefficient = polcoef(F23_4,j,W));
      my(numerator = subst(coefficient,T,s*z/(2-z))*(2-z)^4);
      numerator = lift(simplify(Mod(numerator,field_polynomial)));
      optimal_values[j+1] =
        gauss_ideal_valuation(nf,primes[place],numerator,z,field_polynomial)
    );
    my(leading_valuation = optimal_values[24]);
    optimal_values = vector(24,index,optimal_values[index]-leading_valuation);
    must(optimal_values ==
      [51,53,50,44,43,42,46,41,33,35,32,26,25,25,22,20,15,15,14,8,8,8,5,0],
      "wrong HJ optimal stable-target coefficient valuations at 2");
    certify_optimal_newton_hull(optimal_values)
  );

  print("hjlppz\t2\tbranch_divisor\t0,(1_double)\tnaive_target_collision");
  print("hjlppz\t2\tstable_target_branches\t0,1,infinity\tsqrt_minus_23_in_Q2");
  print("hjlppz\t2\tpublished_newton_blocks\t3,4,16\tslopes_-2,-1,0");
  print("hjlppz\t2\toptimal_newton_blocks\t3,16,4\tslopes_-7/3,-9/4,-2");
  print("hjlppz\t2\tgauss_extensions\t>=3\tbad_reduction_stable_target_obstruction")
};

certify_elkies_at_2() =
{
  my(nf = nfinit(q_elkies));
  my(primes = idealprimedec(nf,2));
  my(tauK = Mod(tau_elkies,q_elkies));
  my(leadingK = Mod(pollead(P_elkies,x),q_elkies));
  my(profiles = List());
  must(#primes == 3,"wrong number of Elkies primes above 2");
  for(i = 1, #primes,
    my(e = primes[i][3], f = primes[i][4]);
    my(tau_valuation = idealval(nf,tauK,primes[i]));
    my(leading_valuation = idealval(nf,leadingK,primes[i]));
    my(normalized_leading = leading_valuation - tau_valuation);
    my(residue = lift(Mod(normalized_leading,23)));
    listput(profiles,[e,f,tau_valuation,leading_valuation,normalized_leading]);
    must(idealnorm(nf,primes[i]) == 2^f,
         "wrong norm for Elkies prime above 2");
    must(residue != 0,
         "Elkies leading valuation is divisible by 23 above 2");
    print("elkies\t2\tprime_ideal_",i,"_e",e,"_f",f,
          "\t",tau_valuation,",",leading_valuation,",",normalized_leading,
          "\tbad_reduction_mod23_",residue)
  );
  must(vecsort(Vec(profiles)) ==
       [[1,1,39,27,-12],[1,1,42,27,-15],[1,2,49,27,-22]],
       "wrong Elkies tau/leading valuation profiles above 2");
  print("elkies\t2\tall_prime_ideals\t3\tbad_reduction_leading_obstruction")
};

print("cover\tprime\tlocus\tdegree_or_contribution\tstatus");
certify_hjlppz_at_2();
certify_elkies_at_2();
print("# PASS_CHARACTERISTIC_2_REDUCTION_CERTIFICATE");
quit(0);
