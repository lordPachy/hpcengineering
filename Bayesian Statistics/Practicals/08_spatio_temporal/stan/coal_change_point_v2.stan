
functions {

    // Computes vector of lp
    vector compute_logp(array[] int obs, real early_rate, real late_rate){
        
        // Deduce size of data and uniform contribution
        int T = size(obs);
        real log_unif = -log(T);

        // Compute contributions vector and return
        vector[T] lp = rep_vector(log_unif, T);
        for (s in 1:T) {
            for (t in 1:T) {
                lp[s] += poisson_lpmf(obs[t] | t < s ? early_rate : late_rate);
            }
        }
        return lp;
        
    }
    
    // Computes the vector of probabilites for the posterior distribution of s
    vector compute_probs(vector lp) {
        return softmax(lp);
    }

    // Computes the marginal likelihood lpdf
    real marginal_likelihood_logpdf(vector lp){
        return log_sum_exp(lp);
    }
}

data {
    int<lower=1> T;
    array[T] int<lower=0> y;
    
    real<lower=0> r_e;
    real<lower=0> r_l;
}

transformed data {
    real log_unif = -log(T);
}

parameters {
    real<lower=0> e;
    real<lower=0> l;
}

model {
    // Likelihood
    target += marginal_likelihood_logpdf(compute_logp(y, e, l));

    // Prior
    e ~ exponential(r_e);
    l ~ exponential(r_l);
}

generated quantities {
    int<lower=1, upper=T> s = categorical_rng(compute_probs(compute_logp(y,e,l))); 
}

