test_that("duplicate aggregation and zero-variance exclusion preserve the intended score", {
  alpha <- rbind(c(.7,.2,.1), c(.8,.1,.1), c(.1,.8,.1), c(.2,.2,.6))
  fit <- list(alpha = alpha, V = c(.1,.2,.3,0),
    mu = matrix(c(.03,.04,.05,0), 4, 3),
    mu2 = matrix(c(.03,.04,.05,0)^2 + c(.001,.002,.003,0), 4, 3),
    KL = c(.2,.3,.4,0))
  configuration <- piw_dominant_configuration(alpha, fit$V)
  expect_identical(configuration$gamma, c(1L,2L))
  expect_identical(configuration$component_gamma, c(1L,1L,2L,3L))
  expect_equal(configuration$aggregated_prior_variance, c(.3,.3))
  R0 <- toeplitz(.6^(0:2)); v <- c(.03,.04,-.01); N <- 2000
  result <- piw_fixed_score(fit, v, R0, N, configuration)
  A <- rbind(c(1,1,0,0),c(0,0,1,0))
  B <- R0[1:2,1:2]
  means <- fit$mu[cbind(1:4,configuration$component_gamma)]
  variances <- fit$mu2[cbind(1:4,configuration$component_gamma)]-means^2
  residual <- v[1:2]-drop(B %*% A %*% means)
  expected <- -log(2*pi/N)-as.numeric(determinant(B,logarithm=TRUE)$modulus)/2 -
    N/2*(drop(crossprod(residual,solve(B,residual)))+
      sum(diag(t(A)%*%B%*%A%*%diag(variances))))
  expect_equal(result$active_loglik, expected, tolerance=1e-12)
  expect_equal(result$KL, sum(fit$KL))
  fit$alpha[4,] <- c(.8,.1,.1)
  changed <- piw_dominant_configuration(fit$alpha,fit$V)
  expect_equal(piw_fixed_score(fit,v,R0,N,changed),result)
  fit$V[] <- 0
  empty <- piw_dominant_configuration(fit$alpha,fit$V)
  expect_length(empty$gamma,0)
  expect_equal(piw_fixed_score(fit,v,R0,N,empty)$active_loglik,0)
  tiny <- piw_dominant_configuration(alpha,c(.1,.2,.3,1e-30))
  expect_identical(tiny$gamma,1:3)
})

test_that("joint t gradients and their infinite boundary are numerically stable", {
  set.seed(771)
  J <- 25; N <- 2000
  X <- matrix(rnorm(40*J),40,J); R0 <- cov2cor(crossprod(X))
  v <- rnorm(J,sd=.045)
  for (gamma in list(c(2L,8L,17L),integer())) {
    cache <- piw_prepare_configuration(v,R0,N,gamma,piw_spectrum(R0,v))
    for (lambda in c(.001,.05,.2)) {
      s <- piw_reference_summary(lambda,cache)
      for (eta in c(.1,1,20,500,1e6,1e9,Inf)) {
        value <- piw_t_value(eta,s,cache)
        h <- 1e-6
        numeric_lambda <- (piw_t_value(eta,piw_reference_summary(lambda+h,cache),cache)$inactive_loglik-
          piw_t_value(eta,piw_reference_summary(lambda-h,cache),cache)$inactive_loglik)/(2*h)
        expect_lt(abs(value$lambda_derivative-numeric_lambda)/(1+abs(numeric_lambda)),1e-6)
        if (is.finite(eta)) {
          h <- eta*1e-4
          numeric_eta <- (piw_t_value(eta+h,s,cache)$inactive_loglik-
            piw_t_value(eta-h,s,cache)$inactive_loglik)/(2*h)
          expect_lt(abs(-value$inverse_eta_derivative/eta^2-numeric_eta)/
            (1+abs(numeric_eta)),1e-6)
          independent <- piw_inactive_loglik(eta,s$active_quadratic,s$residual,
            s$logdet_conditional,J,length(gamma),N)
          expect_equal(value$inactive_loglik,independent,tolerance=1e-9)
        } else {
          # One-sided inverse-concentration derivative at the actual boundary.
          h <- 1e-8
          slope <- (piw_t_value(1/h,s,cache)$inactive_loglik-value$inactive_loglik)/h
          expect_lt(abs(value$inverse_eta_derivative-slope)/
            (1+abs(value$inverse_eta_derivative)),1e-4)
        }
      }
    }
  }
})

test_that("joint optimization agrees with independent dense-matrix benchmarks", {
  set.seed(130)
  J <- 8; N <- 2000; R0 <- toeplitz(.7^(0:7))
  direct <- function(v,gamma,eta,lambda) {
    R <- (1-lambda)*R0+lambda*diag(J)
    others <- setdiff(seq_len(J),gamma); d <- length(others)
    if (length(gamma)) {
      B <- R[gamma,gamma,drop=FALSE]; C <- R[others,gamma,drop=FALSE]
      S <- R[others,others,drop=FALSE]-C%*%solve(B,t(C))
      residual <- v[others]-drop(C%*%solve(B,v[gamma]))
      active <- drop(crossprod(v[gamma],solve(B,v[gamma])))
    } else { S<-R; residual<-v; active<-0 }
    if (is.infinite(eta)) {
      covariance <- S/N
      return(-d/2*log(2*pi)-as.numeric(determinant(covariance,logarithm=TRUE)$modulus)/2-
        drop(crossprod(residual,solve(covariance,residual)))/2)
    }
    df <- eta+length(gamma)+2
    scale <- (eta/N+active)/df*S
    lgamma((df+d)/2)-lgamma(df/2)-d/2*log(df*pi)-
      as.numeric(determinant(scale,logarithm=TRUE)$modulus)/2-
      (df+d)/2*log1p(drop(crossprod(residual,solve(scale,residual)))/df)
  }
  for (i in 1:6) {
    v <- rnorm(J,sd=c(.003,.03,.3)[(i-1)%%3+1])
    gamma <- if (i<=3) c(2L,5L) else integer()
    cache <- piw_prepare_configuration(v,R0,N,gamma,piw_spectrum(R0,v))
    normal <- piw_optimize_normal(cache,.001,.5)
    result <- piw_optimize_joint_t(cache,.001,.5,normal_start=normal)
    grid <- expand.grid(lambda=seq(.001,.5,length.out=31),
                        eta=c(exp(seq(log(1e-6),log(1e7),length.out=51)),Inf))
    benchmark <- vapply(seq_len(nrow(grid)),function(k) {
      direct(v,gamma,grid$eta[k],grid$lambda[k])
    },numeric(1))
    expect_gte(result$inactive_loglik,max(benchmark)-1e-6)
    expect_gte(result$inactive_loglik,
      direct(v,gamma,normal$eta0,normal$lambda)-1e-6)
    expect_true(result$converged)
    expect_true(result$lambda>=.001 && result$lambda<=.5)
    expect_true(result$eta0>=1e-6)
  }
  # A null data vector favors the lower eta bound; no arbitrary gamma is used.
  fit <- susie_piw(v=rep(0,J),R0=R0,N=N,L=1:3,eta0_min=.002,parameter_method="joint_t")
  expect_equal(fit$scores$active_L,rep(0L,3))
  expect_equal(fit$eta0,.002)
  expect_equal(fit$selected_L,1L)
  expect_equal(fit$reported_L,0L)
  expect_true(all(fit$scores$eta0_status=="lower"))
  expect_error(susie_piw(v=rep(0,J),R0=R0,N=N,eta0_min=0,parameter_method="joint_t"),"eta0_min")
  # The supported extreme floor must not turn the transformed gradient into
  # 0/0 when eta_scale / (eta_scale + eta0_min) rounds to exactly one.
  cache <- piw_prepare_configuration(rep(.1,J),R0,N,2L,
                                      piw_spectrum(R0,rep(.1,J)))
  extreme <- piw_optimize_joint_t(cache,.001,.5,
                                     eta0_min=.Machine$double.eps)
  expect_true(all(is.finite(extreme$gradient)))
  expect_true(all(is.finite(extreme$candidates$inactive_loglik)))
  expect_true(extreme$converged)
})
