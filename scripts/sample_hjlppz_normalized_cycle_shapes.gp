\\ Recover Frobenius on the normalization from two primitive plane models.
\\
\\ The published (23,8) equation and the optimal (23,4) equation define the
\\ same degree-23 function field over Q(T).  A repeated specialization away
\\ from T(T^2+23)=0 is a collision in a chosen primitive coordinate, not a
\\ ramified fiber of the normalized cover.  At an ordinary node whose
\\ repeated irreducible coordinate factor has degree d, the tangent-cone
\\ discriminant decides whether the two branches contribute d+d (split) or
\\ 2d (nonsplit) to the normalized Frobenius shape.  The two coordinates are
\\ required to give the same normalized shape, including when both collide.

hjlppz_path = getenv("M23_ZETA_HJLPPZ_POLY");
if(type(hjlppz_path) != "t_STR" || #hjlppz_path == 0, error("M23_ZETA_HJLPPZ_POLY is required"));
optimal_path = getenv("M23_ZETA_OPTIMAL_POLY");
if(type(optimal_path) != "t_STR" || #optimal_path == 0, error("M23_ZETA_OPTIMAL_POLY is required"));
bound_text = getenv("M23_ZETA_CYCLE_BOUND");
prime_bound = if(type(bound_text) == "t_STR" && #bound_text > 0, eval(bound_text), 500);
only_primes_text = getenv("M23_ZETA_ONLY_PRIMES");
only_primes = if(type(only_primes_text) == "t_STR" && #only_primes_text > 0, Set(eval(Str("[",only_primes_text,"]"))), []);

read(hjlppz_path);
read(optimal_path);
F23_4_recip = W^23 * subst(F23_4,W,1/W);

is_excluded_prime(p) =
  (p == 2 || p == 3 || p == 5 || p == 7 || p == 11 || p == 23);

degree_csv_vector(degrees) =
{
  my(result = "");
  for(i = 1, #degrees,
    if(#result > 0, result = Str(result, ","));
    result = Str(result, degrees[i])
  );
  return(result)
};

factor_degree_vector(factor_degrees) =
{
  my(result = List());
  for(i = 1, matsize(factor_degrees)[1],
    for(j = 1, factor_degrees[i,2],
      listput(result, poldegree(factor_degrees[i,1], x))
    )
  );
  return(vecsort(Vec(result)))
};

degree_one_count(degrees) =
{
  my(result = 0);
  for(i = 1, #degrees, if(degrees[i] == 1, result++));
  return(result)
};

is_true_branch(p, t_value) =
  (t_value == 0 || (t_value^2 + 23) % p == 0);

model_profile(poly, root_variable, t_value, p) =
{
  my(f = subst(subst(poly, T, t_value), root_variable, x));
  my(ft = subst(subst(deriv(poly,T), T, t_value), root_variable, x));
  my(ftt = subst(subst(deriv(deriv(poly,T),T), T, t_value), root_variable, x));
  my(ftx = subst(subst(deriv(deriv(poly,T),root_variable), T, t_value), root_variable, x));
  my(fxx = subst(subst(deriv(deriv(poly,root_variable),root_variable), T, t_value), root_variable, x));
  my(fp = Mod(1,p) * f, ftp = Mod(1,p) * ft);
  my(fttp = Mod(1,p) * ftt, ftxp = Mod(1,p) * ftx, fxxp = Mod(1,p) * fxx);
  my(factors, degrees, repeated = 0);

  if(poldegree(fp, x) != 23, return([0, [], 0, "degree-drop"]));
  factors = factormod(fp);
  if(poldegree(gcd(fp, deriv(fp, x)), x) <= 0,
    degrees = factor_degree_vector(factors);
    return([1, degrees, degree_one_count(degrees), "etale"])
  );

  if(is_true_branch(p,t_value), return([0, [], 0, "branch"]));
  degrees = List();
  for(i = 1, matsize(factors)[1],
    my(h = factors[i,1], exponent = factors[i,2], d = poldegree(h,x));
    if(exponent == 1,
      listput(degrees,d),
      if(exponent != 2, return([0, [], 0, "non-nodal-multiplicity"]));
      repeated++;
      if(poldegree(gcd(h,ftp),x) != d,
        return([0, [], 0, "not-plane-singular"]));
      if(poldegree(gcd(h,fxxp),x) == d,
        return([0, [], 0, "vertical-tangent"]));
      my(tangent_disc = (ftxp^2 - fttp*fxxp) % h);
      if(tangent_disc == 0,
        return([0, [], 0, "degenerate-tangent-cone"]));
      my(alpha = ffgen(h,'a));
      my(disc_value = subst(tangent_disc,x,alpha));
      if(disc_value^((p^d-1)/2) == 1,
        listput(degrees,d); listput(degrees,d),
        listput(degrees,2*d)
      )
    )
  );
  if(repeated == 0, return([0, [], 0, "unclassified-collision"]));
  degrees = vecsort(Vec(degrees));
  if(vecsum(degrees) != 23, return([0, [], 0, "wrong-normalized-degree"]));
  return([1, degrees, degree_one_count(degrees), "node-recovered"])
};

sample_t(p, t_value) =
{
  my(hj = model_profile(Fint, V, t_value, p));
  my(optimal = model_profile(F23_4, W, t_value, p));
  my(optimal_recip = model_profile(F23_4_recip, W, t_value, p));
  my(good = 0, source = "none", degrees = "NA", fixed = 0);

  if(hj[1] && optimal[1] && hj[2] != optimal[2],
    error(Str("two-model Frobenius mismatch at p=", p,
              " t=", t_value, " hj=", degree_csv_vector(hj[2]),
              " optimal=", degree_csv_vector(optimal[2])))
  );
  if(hj[1] && optimal_recip[1] && hj[2] != optimal_recip[2],
    error(Str("HJ/reciprocal Frobenius mismatch at p=", p,
              " t=", t_value, " hj=", degree_csv_vector(hj[2]),
              " reciprocal=", degree_csv_vector(optimal_recip[2])))
  );
  if(optimal[1] && optimal_recip[1] && optimal[2] != optimal_recip[2],
    error(Str("optimal/reciprocal Frobenius mismatch at p=", p,
              " t=", t_value, " optimal=", degree_csv_vector(optimal[2]),
              " reciprocal=", degree_csv_vector(optimal_recip[2])))
  );
  if(hj[1] && optimal[1],
    good = 1;
    if(hj[4] == "etale" && optimal[4] == "etale", source = "both-etale",
      if(hj[4] == "node-recovered" && optimal[4] == "node-recovered",
        source = "both-node-recovered",
        if(hj[4] == "node-recovered", source = "hj-node-recovered",
          source = "optimal-node-recovered")));
    degrees = degree_csv_vector(hj[2]); fixed = hj[3],
    if(hj[1],
      good = 1; source = Str("hj-only-",hj[4]);
      degrees = degree_csv_vector(hj[2]); fixed = hj[3],
      if(optimal[1],
        good = 1; source = Str("optimal-only-",optimal[4]);
        degrees = degree_csv_vector(optimal[2]); fixed = optimal[3]
      )
    )
  );
  if(!good && optimal_recip[1],
    good = 1; source = Str("optimal-reciprocal-only-",optimal_recip[4]);
    degrees = degree_csv_vector(optimal_recip[2]); fixed = optimal_recip[3]
  );
  if(good && optimal_recip[1], source = Str(source,"-reciprocal-checked"));

  if(good,
    print(p, "\t", t_value, "\t1\t", fixed - 1, "\t", fixed,
          "\t", degrees, "\t", source, "\t", hj[4], "\t", optimal[4],
          "\t", optimal_recip[4]),
    print(p, "\t", t_value, "\t0\tNA\tNA\tNA\t", source,
          "\t", hj[4], "\t", optimal[4], "\t", optimal_recip[4])
  )
};

sample_prime(p) =
{
  if(#only_primes > 0,
    if(!setsearch(only_primes,p), return()),
    if(is_excluded_prime(p), return())
  );
  for(t_value = 0, p - 1, sample_t(p, t_value))
};

print("prime\tt_residue\tgood\ta_p\tfixed_points\tfactor_degrees\tmodel_source\thjlppz_status\toptimal_status\toptimal_reciprocal_status");
forprime(p = 2, prime_bound, sample_prime(p));
