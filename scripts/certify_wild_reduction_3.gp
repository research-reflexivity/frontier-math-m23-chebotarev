\\ Exact characteristic-3 reduction certificate for the two M23 covers.
\\
\\ For HJLPPZ, factorization over the residue Gauss field F_3(T)
\\ proves that the Gauss valuation has several extensions to the degree-23
\\ function field.  This is an intrinsic obstruction to a connected good
\\ special fiber.  For Elkies, exact maximal-order valuations give a
\\ leading-coefficient obstruction at every prime ideal above 3.

hjlppz_path = getenv("M23_ZETA_HJLPPZ_POLY");
if(type(hjlppz_path) != "t_STR" || #hjlppz_path == 0, error("M23_ZETA_HJLPPZ_POLY is required"));
optimal_path = getenv("M23_ZETA_OPTIMAL_POLY");
if(type(optimal_path) != "t_STR" || #optimal_path == 0, error("M23_ZETA_OPTIMAL_POLY is required"));
elkies_path = getenv("M23_ZETA_ELKIES_COVER");
if(type(elkies_path) != "t_STR" || #elkies_path == 0, error("M23_ZETA_ELKIES_COVER is required"));

read(hjlppz_path);
read(optimal_path);
read(elkies_path);

must(flag, message) =
{
  if(!flag,
    print("CERTIFICATE_FAILURE: ", message);
    quit(1)
  )
};

certify_hjlppz_at_3() =
{
  my(branch = Mod(1,3) * T * (T^2 + 23));
  my(branch_factors = factor(branch));
  must(matsize(branch_factors)[1] == 3,
       "HJ branch divisor does not split into three factors at 3");
  for(i = 1, 3,
    must(poldegree(branch_factors[i,1],T) == 1 &&
         branch_factors[i,2] == 1,
         "HJ branch divisor is not reduced at 3")
  );
  must(poldegree(gcd(branch,deriv(branch,T)),T) == 0,
       "HJ branch divisor is not squarefree at 3");

  \\ Fint differs from the monic equation F by (T^2+23)^4, a unit
  \\ in the Gauss field F_3(T).  Its horizontal factorization therefore
  \\ gives the residual factorization of F over F_3(T).
  my(published = Mod(1,3) * Fint);
  my(published_factors = factor(published));
  my(pub_constant = 0, pub_twelve = 0, vertical_multiplicity = 0);
  must(poldisc(subst(published,V,x),x) == 0,
       "HJ published discriminant unexpectedly nonzero at 3");
  must(matsize(published_factors)[1] == 4,
       "wrong HJ published factor count at 3");
  for(i = 1, matsize(published_factors)[1],
    my(h = published_factors[i,1], exponent = published_factors[i,2]);
    if(poldegree(h,V) == 0,
      vertical_multiplicity += exponent,
      if(poldegree(h,V) == 1 && exponent == 11,
        pub_constant = h,
        if(poldegree(h,V) == 12 && exponent == 1,
          pub_twelve = h,
          must(0,"unexpected horizontal HJ published factor at 3")
        )
      )
    )
  );
  must(vertical_multiplicity == 7 && pub_constant == V && pub_twelve != 0,
       "wrong HJ published horizontal blocks at 3");
  must(poldegree(gcd(pub_constant,pub_twelve),V) == 0,
       "HJ published residual blocks are not coprime over F_3(T)");

  \\ The independent optimal coordinate is monic after division by a
  \\ Gauss unit.  It refines the degree-11 block into coprime blocks 9+2.
  my(optimal = Mod(1,3) * F23_4);
  my(optimal_factors = factor(optimal));
  my(opt_nine = 0, opt_two = 0, opt_twelve = 0, opt_vertical = 0);
  must(poldisc(subst(optimal,W,x),x) == 0,
       "HJ optimal discriminant unexpectedly nonzero at 3");
  must(matsize(optimal_factors)[1] == 4,
       "wrong HJ optimal factor count at 3");
  for(i = 1, matsize(optimal_factors)[1],
    my(h = optimal_factors[i,1], exponent = optimal_factors[i,2]);
    if(poldegree(h,W) == 0,
      opt_vertical += exponent,
      if(poldegree(h,W) == 1 && exponent == 9,
        opt_nine = h,
        if(poldegree(h,W) == 2 && exponent == 1,
          opt_two = h,
          if(poldegree(h,W) == 12 && exponent == 1,
            opt_twelve = h,
            must(0,"unexpected horizontal HJ optimal factor at 3")
          )
        )
      )
    )
  );
  must(opt_vertical == 2 && opt_nine != 0 && opt_two != 0 && opt_twelve != 0,
       "wrong HJ optimal horizontal blocks at 3");
  must(poldegree(gcd(opt_nine,opt_two),W) == 0 &&
       poldegree(gcd(opt_nine,opt_twelve),W) == 0 &&
       poldegree(gcd(opt_two,opt_twelve),W) == 0,
       "HJ optimal residual blocks are not pairwise coprime over F_3(T)");

  print("hjlppz\t3\tbranch_divisor\t0,1,2\treduced_tame_marking");
  print("hjlppz\t3\tpublished_gauss_blocks\t11,12\tcoprime_hensel_split");
  print("hjlppz\t3\toptimal_gauss_blocks\t9,2,12\tcoprime_hensel_split");
  print("hjlppz\t3\tgauss_extensions\t>=3\tbad_reduction_connectedness_obstruction")
};

certify_elkies_at_3() =
{
  my(nf = nfinit(q_elkies));
  my(primes = idealprimedec(nf,3));
  my(tauK = Mod(tau_elkies,q_elkies));
  my(leadingK = Mod(pollead(P_elkies,x),q_elkies));
  my(profiles = List());
  must(#primes == 3,"wrong number of Elkies primes above 3");
  for(i = 1, #primes,
    my(e = primes[i][3], f = primes[i][4]);
    my(tau_valuation = idealval(nf,tauK,primes[i]));
    my(leading_valuation = idealval(nf,leadingK,primes[i]));
    my(normalized_leading = leading_valuation - tau_valuation);
    my(residue = lift(Mod(normalized_leading,23)));
    listput(profiles,[e,f,tau_valuation,leading_valuation,normalized_leading]);
    must(idealnorm(nf,primes[i]) == 3,
         "wrong norm for Elkies prime above 3");
    must(residue != 0,
         "Elkies leading valuation is divisible by 23 above 3");
    print("elkies\t3\tprime_ideal_",i,"_e",e,"_f",f,
          "\t",tau_valuation,",",leading_valuation,",",normalized_leading,
          "\tbad_reduction_mod23_",residue)
  );
  must(vecsort(Vec(profiles)) ==
       [[1,1,18,2,-16],[1,1,37,2,-35],[2,1,36,4,-32]],
       "wrong Elkies tau/leading valuation profiles above 3");
  print("elkies\t3\tall_prime_ideals\t3\tbad_reduction_leading_obstruction")
};

print("cover\tprime\tlocus\tdegree_or_contribution\tstatus");
certify_hjlppz_at_3();
certify_elkies_at_3();
print("# PASS_CHARACTERISTIC_3_REDUCTION_CERTIFICATE");
quit(0);
