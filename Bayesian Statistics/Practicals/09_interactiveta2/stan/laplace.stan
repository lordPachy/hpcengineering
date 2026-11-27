
  data {
    int<lower=0> N;
    int<lower=0> P;
    matrix[N, P] X;
    vector[N] y;
  }
  parameters {
    real alpha;
    vector[P] beta;
    real<lower=0> sigma;
    real<lower=0> tau;
  }
  model {
    alpha ~ normal(0, 10);
    tau ~ cauchy(0, 1);
    sigma ~ normal(0, 5);
    beta ~ normal(0, tau);

    y ~ normal(alpha + X * beta, sigma);
  }
  generated quantities {
    vector[N] log_lik;
    for (i in 1:N) {
      log_lik[i] = normal_lpdf(y[i] | alpha + X[i] * beta, sigma);
    }
  }

