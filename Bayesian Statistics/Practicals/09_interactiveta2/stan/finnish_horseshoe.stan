
  data {
    int<lower=0> N;
    int<lower=0> P;
    matrix[N, P] X;
    vector[N] y;
  }
  parameters {
    real alpha;
    vector[P] z;
    vector<lower=0>[P] lambda;
    real<lower=0> tau;
    real<lower=0> sigma;
  }
  transformed parameters {
    vector[P] beta = z .* lambda * tau;
  }
  model {
    alpha ~ normal(0, 10);
    sigma ~ normal(0, 5);
    tau ~ cauchy(0, 1);
    lambda ~ cauchy(0, 1);
    z ~ std_normal();

    y ~ normal(alpha + X * beta, sigma);
  }
  generated quantities {
    vector[N] log_lik;
    for (i in 1:N) {
      log_lik[i] = normal_lpdf(y[i] | alpha + X[i] * beta, sigma);
    }
  }

