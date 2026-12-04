//
// Model v0.0
//    - describes reinfections as constant-rate (exponentially distributed) events
//    - describes treatment failures as a mixture of periodic (Weibull distributed) events and constant-rate (exponentially distributed) events

data {
  // Things that are data structure and strictly data items:
  int<lower=0>                N;                          // The number of individuals
  int<lower=0>                Neps;                       // Each observed duration (time interval)
  array[Neps] int<lower=0,upper=1> PQ;                   // Whether PQ was given preceding the episode (0 or 1)
  array[Neps] real<lower=0> Durations;                   // Vector of durations
  array[Neps] int<lower=-1,upper=1> Censored;            // 0: observed; 1: right censored
  array[Neps] int<lower=1,upper=N> ID_of_Patient;        // The patient ID number for each duration
}

parameters { // Define unknown quantities that Stan will sample
  real                  logit_p;            // Logit proportion of failures (vs. reinfs) when no PQ given - i.e. log odds of failure without PQ
  real                  logit_EarlyL;       // or logit q: Logit proportion of failures that are periodic (vs. constant-rate) - i.e. log odds of periodic failure if it's a failure
  real<lower=0>         lambda;             // ReInfection rate - inv_lambda is inverse lambda, mean time to reinfection
  real<lower=0>         gamma;              // Constant-rate failure rate - inv_gamma is inverse gamma, mean time to constant-rate failure
  real                  PQ_effect;          // Effect of PQ on changing the log odds of failure (i.e. logit p). PQ_effect is defined and operates on the logit scale.
  real<lower=0>         schiz_shape;        // or k: Weibull shape parameter - change in periodic failure risk over time if it's a periodic failure
  real<lower=0>         schiz_scale;        // or mu: Weibull scale parameter - timescale over which we expect periodic failures to occur
}

transformed parameters{ // Define relevant deterministic functions of the parameters that will be useful later (for the likelihood, derived quantities, or output)
  // We define log scale parameters from inverse logit transformation
  // NB.  reinfection             1-p               log_1m_p
  //      failure                 p                 log_p
  //      periodic failure        p x EarlyL        log_p + log_EarlyL
  //      constant-rate failure   p x (1 - EarlyL)  log_p + log_1m_EarlyL
  // We also compute the failure vs. reInfection and periodic failure vs. constant-rate failure mixing proportions
  //    - the former is computed separately for No PQ and PQ

  real log_p;    // log proportion (probability) of failure vs. reinf without primaquine
  real log_p_PQ; // log proportion of failure vs. reinf with primaquine

  real log_EarlyL = log_inv_logit(logit_EarlyL); // converts logit_EarlyL (log odds of periodic failure) to a log probability of periodic failure (which becomes log_EarlyL)

  // The 1 minus log proportions
  real log_1m_p; // reinfection vs. failure without primaquine
  real log_1m_p_PQ; // reinfection vs. failure with primaquine

  real log_1m_EarlyL = log1m_inv_logit(logit_EarlyL); // probability of constant-rate failure vs. periodic failure

  real inv_lambda = 1/lambda; // mean time to reinfection
  real inv_gamma = 1/gamma; // mean time to constant-rate failure

  log_p = log_inv_logit(logit_p);// Probability of failure without PQ.
  log_1m_p = log1m_inv_logit(logit_p);// Probability of reinfection without PQ.

  log_p_PQ = log_inv_logit(logit_p+PQ_effect);// Probability of failure with PQ.
  log_1m_p_PQ = log1m_inv_logit(logit_p+PQ_effect); // Probability of reinfection with PQ.

}

model {

  // ********* Prior *********
  // Specify prior beliefs about the distribution of each model parameter. NB. we express time in days.
  inv_lambda ~ normal(2190, 931) T[0,]; // NB. inverse lambda is mean time to reinfection. T[0,] truncates the left end of the normal distribution at 0 because it's not possible to have a negative mean time to reinfection.
  target += -2 * log(lambda); // adjusts/corrects for the fact that putting a prior on inverse lambda rather than just lambda (Jacobian adjustment)

  inv_gamma ~ normal(270, 90) T[0,]; // NB. inverse gamma is mean time to constant-rate failure
  target += -2 * log(gamma);

  schiz_shape ~ normal(5,1);
  schiz_scale ~ normal(45,10);

  // The probability of failure (vs. reinfection) without PQ
  logit_p ~ normal(1,1);

  // The probability of periodic failure (vs. constant-rate failure)
  logit_EarlyL ~ normal(0,1);

  // Drug effect - the effect of PQ on altering the log-odds of failure
  PQ_effect ~ normal(-3,1);

  // ********* Likelihood *********
  // We iterate through each time to infection and add to log likelihood
  for(i in 1:Neps){
      int Ind;
      array[3] real log_probs;
      if(Censored[i] == 0){ // this is an observed time to new infection
        if(PQ[i]==0){ // Episode NOT treated with primaquine

          // No PQ: reInfection, periodic failure, or constant-rate failure
          // reInfection
          log_probs[1] = log_1m_p + exponential_lpdf(Durations[i] | lambda);
          // Periodic failure
          log_probs[2] = log_p + log_EarlyL + weibull_lpdf(Durations[i] | schiz_shape, schiz_scale);
          // Constant-rate failure
          log_probs[3] = log_p + log_1m_EarlyL + exponential_lpdf(Durations[i] | gamma);

          target += log_sum_exp(log_probs);
        } else { // Episode treated with PQ: log-odds of failure reduced by PQ_effect
          // reInfection
          log_probs[1] = log_1m_p_PQ + exponential_lpdf(Durations[i] | lambda);
          // Periodic failure
          log_probs[2] = log_p_PQ + log_EarlyL + weibull_lpdf(Durations[i] | schiz_shape, schiz_scale);
          // Constant-rate failure
          log_probs[3] = log_p_PQ + log_1m_EarlyL + exponential_lpdf(Durations[i] | gamma);

          target += log_sum_exp(log_probs);
        }
      } else { // this is a right censored time to new infection

        if(PQ[i]==0){ // Episode NOT treated with primaquine
          // No PQ: reInfection, periodic failure, or constant-rate failure
          // reInfection
          log_probs[1] = log_1m_p + exponential_lccdf(Durations[i] | lambda);
          // Periodic failure
          log_probs[2] = log_p + log_EarlyL + weibull_lccdf(Durations[i] | schiz_shape, schiz_scale);
          // Constant-rate failure
          log_probs[3] = log_p + log_1m_EarlyL + exponential_lccdf(Durations[i] | gamma);

          target += log_sum_exp(log_probs);
        } else { // Episode treated with PQ: log-odds of failure reduced by PQ_effect
          // reInfection
          log_probs[1] = log_1m_p_PQ + exponential_lccdf(Durations[i] | lambda);
          // Periodic failure
          log_probs[2] = log_p_PQ + log_EarlyL + weibull_lccdf(Durations[i] | schiz_shape, schiz_scale);
          // Constant-rate failure
          log_probs[3] = log_p_PQ + log_1m_EarlyL + exponential_lccdf(Durations[i] | gamma);

          target += log_sum_exp(log_probs);
        }
      }
    }
}

generated quantities {

  // vector[Neps] log_lik;
  matrix[Neps,3] prob_labels;

  // This computes respective densities of each mixture component. i.e. computes, for every episode and every posterior draw,
  // the probability that that episode was caused by reinfection, periodic failure, or constant-rate failure, given the fitted model parameters and observed recurrence time.
  // NB. no. of posterior draws = no. post-warm-up iterations x no. chains, divided by the amount of thinning.
  // Then for every episode, divides each raw probability by the sum of the 3 raw output probabilities to normalise them so they sum to 1.
  for(i in 1:Neps){
    int Ind;
    vector[3] prob_labels_raw;

    if(Censored[i]==0){
      if(PQ[i]==0){ // No PQ
        // Reinfection
        prob_labels_raw[1] = exp(log_1m_p)*exp(exponential_lpdf(Durations[i] | lambda));
        // Periodic failure
        prob_labels_raw[2] = exp(log_p)*exp(log_EarlyL)*exp(weibull_lpdf(Durations[i] | schiz_shape, schiz_scale));
        // Constant-rate failure
        prob_labels_raw[3] = exp(log_p)*exp(log_1m_EarlyL)*exp(exponential_lpdf(Durations[i] | gamma));
      }
      if(PQ[i]==1){ // PQ
        // Reinfection
        prob_labels_raw[1] = exp(log_1m_p_PQ)*exp(exponential_lpdf(Durations[i] | lambda));
        // Periodic failure
        prob_labels_raw[2] = exp(log_p_PQ)*exp(log_EarlyL)*exp(weibull_lpdf(Durations[i] | schiz_shape, schiz_scale));
        // Constant-rate failure
        prob_labels_raw[3] = exp(log_p_PQ)*exp(log_1m_EarlyL)*exp(exponential_lpdf(Durations[i] | gamma));
      }
    }

    if(Censored[i] == 1){ // this is a right censored time to new infection
      if(PQ[i]==0){ // No PQ
        // Reinfection
        prob_labels_raw[1] = exp(log_1m_p)*exp(exponential_lccdf(Durations[i] | lambda));
        // Periodic failure
        prob_labels_raw[2] = exp(log_p)*exp(log_EarlyL)*exp(weibull_lccdf(Durations[i] | schiz_shape, schiz_scale));
        // Constant-rate failure
        prob_labels_raw[3] = exp(log_p)*exp(log_1m_EarlyL)*exp(exponential_lccdf(Durations[i] | gamma));
      }

      if(PQ[i]==1){ // PQ
        // Reinfection
        prob_labels_raw[1] = exp(log_1m_p_PQ)*exp(exponential_lccdf(Durations[i] | lambda));
        // Periodic failure
        prob_labels_raw[2] = exp(log_p_PQ)*exp(log_EarlyL)*exp(weibull_lccdf(Durations[i] | schiz_shape, schiz_scale));
        // Constant-rate failure
        prob_labels_raw[3] = exp(log_p_PQ)*exp(log_1m_EarlyL)*exp(exponential_lccdf(Durations[i] | gamma));
      }
    }

    // normalise to 1
    for(k in 1:3){
      prob_labels[i,k] = prob_labels_raw[k]/sum(prob_labels_raw);
    }
  }
}

