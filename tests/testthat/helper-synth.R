# helper-synth.R
# Tiny, fast, deterministic fixtures for the fit-contract and IDF-drift tests.
# Skipped cleanly if text2vec/glmnet are not installed.

synth_corpus <- function() {
  set.seed(42)
  vocab_by_class <- list(
    alpha = c("alpha","ant","apple","arc","axis"),
    beta  = c("beta","bear","basin","bolt","brick"),
    gamma = c("gamma","goat","grid","gulf","glass"))
  mk <- function(cl, n) {
    w <- vocab_by_class[[cl]]
    txt <- replicate(n, paste(sample(c(w, "the","and","of","a"), 12,
                                      replace = TRUE), collapse = " "))
    data.frame(text = txt, cls = cl, stringsAsFactors = FALSE)
  }
  rbind(mk("alpha", 30), mk("beta", 30), mk("gamma", 30))
}

# Returns a list of closures over a vocabulary + IDF frozen on `pool`.
frozen_pipeline <- function(pool_text) {
  library(text2vec); library(Matrix)
  itok <- function(x) itoken(x, prep, word_tokenizer, progressbar = FALSE)
  vocab <- prune_vocabulary(create_vocabulary(itok(pool_text)),
                            term_count_min = 2)
  vec   <- vocab_vectorizer(vocab)
  tfidf <- TfIdf$new()
  tfidf$fit_transform(create_dtm(itok(pool_text), vec))   # FIT ONCE
  dtm_fn <- function(txt) tfidf$transform(create_dtm(itok(txt), vec))
  list(dtm_fn = dtm_fn, n_features = nrow(vocab))
}

fit_fn  <- function(X, y) {
  library(glmnet)
  lam <- sort(unique(0.05 * c(8,4,2,1)), decreasing = TRUE)
  glmnet(X, y, family = "multinomial", alpha = 0, lambda = lam)
}
pred_fn <- function(m, X) {
  predict(m, X, s = 0.05, type = "class")[, 1]
}
