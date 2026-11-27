
  data {
    int<lower=0> N;
    int<lower=0> P;
    matrix[N, P] X;
    vector[N] y;
    real<lower=0> tau1;
    real<lower=0> tau2;
  }
  parameters {
    real alpha;
    vector[P] beta;
    real<lower=0> sigma;
  }
  model {
    alpha ~ normal(0, 10);
    sigma ~ normal(0, 5);
    for (j in 1:P) {
      target += log_mix(0.5,
                        double_exponential_lpdf(beta[j] | 0, tau1),
                        double_exponential_lpdf(beta[j] | 0, tau2));
    }

    y ~ normal(alpha + X * beta, sigma);
  }
  generated quantities {
    vector[N] log_lik;
    for (i in 1:N) {
      log_lik[i] = normal_lpdf(y[i] | alpha + X[i] * beta, sigma);
    }
  }

