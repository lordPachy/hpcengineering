
functions {
    #include "spt-tools.stan"
}

data {
    int<lower=1> N;     // number of data points
    int<lower=1> T;     // number of time intervals
    int<lower=0> P;     // number of predictors
    matrix[N,T] Y;      // data
    matrix[N,P] X;      // matrix of predictors
    matrix[N,2] coords; // coordinates
    real<lower=0> phi;  // spatial range
    real<lower=0> rho;  // time innovation coefficient
}

transformed data {
    // Spatial covariance matrix
    matrix[N,N] H = cov_exp(coords, phi);

    // Temporal covariance matrix
    matrix[T,T] Ht = cov_time(T, rho);
    
    // Data vectorized
    vector[N*T] Y_vect = to_vector(Y);
}

parameters {
    vector[N] w;                // spatial process
    vector[T] alpha;            // temporal process
    vector[P] beta;             // predictor vectors
    real<lower=0> sigmas;       // spatial std. dev.
    real<lower=0> sigmat;       // temporal std. dev.
    real<lower=0> tau;          // linear std. dev.
}

transformed parameters {
    // Mean vector
    vector[N*T] mu = kron_prod(rep_vector(1,T), (X * beta + w)) + kron_prod(alpha, rep_vector(1,N));
    
    // Spatial Covariance Matrix
    matrix[N,N] Sigma_s = sigmas * sigmas * H;
    matrix[N,N] Lw = cholesky_decompose(Sigma_s);
    
    // Temporal Covariance Matrix
    matrix[T,T] Sigma_t = sigmat * sigmat * Ht;
    matrix[T,T] Lalpha = cholesky_decompose(Sigma_t);
}

model {
    // Likelihood
    Y_vect[1:N*T] ~ normal(mu[1:N*T], tau);

    // Prior
    w ~ multi_normal_cholesky(rep_vector(0,N), Lw);
    alpha ~ multi_normal_cholesky(rep_vector(0,T), Lalpha);
    beta ~ normal(0,5);
    sigmas ~ cauchy(0,1);
    sigmat ~ cauchy(0,1);
    tau ~ cauchy(0,1);
}

