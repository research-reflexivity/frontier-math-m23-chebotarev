\\ Exact prime-ideal certificate for the uniform Chebotarev exceptional sets.

must(flag, message) =
{
  if(!flag, error(Str("EXCEPTIONAL_PLACE_CERTIFICATE_FAILURE: ", message)))
};

vector_csv(values) =
{
  my(result = "[");
  for(i = 1, #values,
    if(i > 1, result = Str(result, ","));
    result = Str(result, values[i])
  );
  return(Str(result, "]"))
};

main() =
{
group_order = 10200960;
excluded_primes = [2,3,5,7,11,23];
must(factor(group_order) == [2,7;3,2;5,1;7,1;11,1;23,1],
     "wrong factorization of |M23|");

\\ The HJLPPZ finite branch divisor is T(T^2+23).  Its discriminant
\\ has support only at 2 and 23, already contained in the group-order set.
hj_branch = T * (T^2 + 23);
must(factor(abs(poldisc(hj_branch))) == [2,2;23,3],
     "unexpected HJLPPZ branch collision support");

\\ Elkies coefficient field and its maximal order.
q_elkies = g^4 + g^3 + 9*g^2 - 10*g + 8;
nf_elkies = nfinit(q_elkies);
must(poldisc(q_elkies) == 1314036, "wrong Elkies polynomial discriminant");
must(nf_elkies.disc == 36501, "wrong Elkies field discriminant");
must(nf_elkies.index == 6, "wrong Elkies power-basis index");
must(factor(abs(nf_elkies.disc)) == [3,1;23,3],
     "wrong support of Elkies field discriminant");

\\ This is the non-rational factor in Elkies's scaling constant tau.
tau_unit = 47323*g^3 - 1084897*g^2 + 7751*g - 711002;
tau_norm = norm(Mod(tau_unit,q_elkies));
must(factor(abs(tau_norm)) == [2,27;3,23;5,10],
     "wrong norm factorization for Elkies tau unit");

expected_profiles = [
  [[1,1],[1,1],[1,2]],
  [[1,1],[2,1],[1,1]],
  [[1,2],[1,2]],
  [[1,4]],
  [[1,2],[1,2]],
  [[4,1]]
];

print("cover\tbase_field\trational_prime\tprime_index\tramification_index\tresidue_degree\tnorm\tideal_generator_integral_basis\tideal_generator_algebraic");

for(i = 1, #excluded_primes,
  my(p = excluded_primes[i]);
  print("hjlppz\tQ\t",p,"\t1\t1\t1\t",p,"\tNA\t(",p,")")
);

for(i = 1, #excluded_primes,
  my(p = excluded_primes[i], decomposition = idealprimedec(nf_elkies,p));
  my(profile = List(), product = idealhnf(nf_elkies,1));
  must(#decomposition == #expected_profiles[i],
       Str("wrong number of Elkies primes above ",p));
  for(j = 1, #decomposition,
    my(prime_ideal = decomposition[j]);
    my(e = prime_ideal[3], f = prime_ideal[4]);
    my(generator_coordinates = prime_ideal[2]);
    my(generator_algebraic = nfbasistoalg(nf_elkies,generator_coordinates));
    my(generated_ideal = idealadd(
      nf_elkies,
      idealhnf(nf_elkies,p),
      idealhnf(nf_elkies,generator_algebraic)
    ));
    listput(profile,[e,f]);
    must(idealhnf(nf_elkies,prime_ideal) == generated_ideal,
         Str("displayed generators do not define prime above ",p," #",j));
    must(idealnorm(nf_elkies,prime_ideal) == p^f,
         Str("wrong norm above ",p," #",j));
    product = idealmul(
      nf_elkies,
      product,
      idealpow(nf_elkies,prime_ideal,e)
    );
    print("elkies\tK_elkies\t",p,"\t",j,"\t",e,"\t",f,"\t",p^f,
          "\t",vector_csv(Vec(generator_coordinates)),
          "\t",Str(lift(generator_algebraic)))
  );
  must(Vec(profile) == expected_profiles[i],
       Str("wrong (e,f) profile above ",p));
  must(product == idealhnf(nf_elkies,p),
       Str("prime ideal product does not recover (",p,")"))
);
};

main();
quit(0);
