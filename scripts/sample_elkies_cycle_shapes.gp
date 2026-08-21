\\ Exact Frobenius factor-degree patterns at Elkies prime ideals.
\\
\\ This is the class-coded analogue of sample_elkies_all_local_laws.gp.
\\ Every retained fiber over F_{p^f} is completely factored.

cover_path = getenv("M23_ZETA_ELKIES_COVER");
if(type(cover_path) != "t_STR" || #cover_path == 0, error("M23_ZETA_ELKIES_COVER is required"));
bound_text = getenv("M23_ZETA_CYCLE_BOUND");
norm_bound = if(type(bound_text) == "t_STR" && #bound_text > 0, eval(bound_text), 500);
only_primes_text = getenv("M23_ZETA_ONLY_PRIMES");
only_primes = if(type(only_primes_text) == "t_STR" && #only_primes_text > 0, Set(eval(Str("[",only_primes_text,"]"))), []);

read(cover_path);

is_excluded_prime(p) =
  (p == 2 || p == 3 || p == 5 || p == 7 || p == 11 || p == 23);

field_element(index, p, residue_degree, generator) =
{
  my(n = index, value = 0 * generator);
  for(power = 0, residue_degree - 1,
    value += (n % p) * generator^power;
    n = n \ p
  );
  return(value)
};

degree_csv(factor_degrees) =
{
  my(result = "", row_count = matsize(factor_degrees)[1]);
  for(i = 1, row_count,
    for(j = 1, factor_degrees[i,2],
      if(#result > 0, result = Str(result, ","));
      result = Str(result, factor_degrees[i,1]);
    )
  );
  return(result)
};

degree_one_count(factor_degrees) =
{
  my(result = 0);
  for(i = 1, matsize(factor_degrees)[1],
    if(factor_degrees[i,1] == 1,
      result += factor_degrees[i,2])
  );
  return(result)
};

sample_place(p, factor_index, factor_polynomial) =
{
  my(residue_degree = poldegree(factor_polynomial, g));
  my(place_norm = p^residue_degree);
  if(place_norm > norm_bound, return());

  my(generator = ffgen(factor_polynomial, 'a));
  my(tau_residue = subst(tau_elkies, g, generator));
  if(tau_residue == 0,
    print("# skipped_place p=", p, " factor=", factor_index,
          " f=", residue_degree, " norm=", place_norm,
          " reason=tau_nonunit");
    return()
  );
  my(beta = subst(B_elkies, g, generator));
  my(rows = List(), bad_indices = List());
  if(poldegree(beta, x) != 23,
    print("# skipped_place p=", p, " factor=", factor_index,
          " f=", residue_degree, " norm=", place_norm, " reason=degree");
    return()
  );

  for(t_index = 0, place_norm - 1,
    my(t_value = field_element(t_index, p, residue_degree, generator));
    my(fiber = beta - t_value);
    if(poldegree(fiber, x) != 23 ||
       poldegree(gcd(fiber, deriv(fiber, x)), x) > 0,
      listput(bad_indices, t_index);
      listput(rows, [t_index, 0, 0, 0, ""]),
      my(factors = factormod(fiber,,1));
      my(fixed = degree_one_count(factors));
      listput(rows, [t_index, 1, fixed - 1, fixed, degree_csv(factors)])
    )
  );

  if(Vec(bad_indices) != [0, 1],
    print("# skipped_place p=", p, " factor=", factor_index,
          " f=", residue_degree, " norm=", place_norm,
          " reason=branch_locus bad_indices=", Vec(bad_indices));
    return()
  );

  for(i = 1, #rows,
    my(row = rows[i]);
    if(row[2],
      print(p, "\t", factor_index, "\t", residue_degree, "\t", place_norm,
            "\t", row[1], "\t1\t", row[3], "\t", row[4], "\t", row[5]),
      print(p, "\t", factor_index, "\t", residue_degree, "\t", place_norm,
            "\t", row[1], "\t0\tNA\tNA\tNA")
    )
  )
};

sample_prime(p) =
{
  if(#only_primes > 0,
    if(!setsearch(only_primes,p), return()),
    if(is_excluded_prime(p), return())
  );
  my(factors = factormod(q_elkies, p));
  for(factor_index = 1, matsize(factors)[1],
    sample_place(p, factor_index, factors[factor_index,1])
  )
};

print("prime\tfactor_index\tresidue_degree\tnorm\tt_index\tgood\ta_p\tfixed_points\tfactor_degrees");
forprime(p = 2, norm_bound, sample_prime(p));
