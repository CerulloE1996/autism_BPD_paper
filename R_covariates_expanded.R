## Explicit expanded option. This does not change the compatibility default.
fn_expanded_covariate_spec <- function(old, raw) {
    getv <- function(nm) {
        j <- which(tolower(names(raw)) == tolower(nm))
        if (length(j) != 1L) stop("Archive variable missing or ambiguous: ", nm)
        as.numeric(raw[[j]])
    }
    spec <- function(value, missing, abs=rep(.125,4), pres=rep(.125,4), pa=.25, pb=.25) {
        force(value); force(missing)
        list(description="See COVARIATE_SPECIFICATION.md", build=function() list(value=value,is_missing=missing),
             accuracy_prior_sd_absent=abs, accuracy_prior_sd_present=pres,
             accuracy_prior_mean_absent=rep(0,4),accuracy_prior_mean_present=rep(0,4),
             on_prevalence=TRUE,prevalence_prior_mean_A=0,prevalence_prior_sd_A=pa,
             prevalence_prior_mean_B=0,prevalence_prior_sd_B=pb)
    }
    ans <- old[c("sex_female","age_decades_centred","verbal_iq_centred")]
    add_factor <- function(nm, variable, levels, reference, abs=rep(.125,4), pres=rep(.125,4)) {
        x <- getv(variable); missing <- !(x %in% levels)
        for (lv in setdiff(levels,reference)) {
            ss <- spec(as.numeric(x==lv),missing,abs,pres)
            ss$missing_indicator_label <- paste0(nm,"_missing")
            value_of_ans <- get("ans", envir = parent.env(environment()))
            value_of_ans[[paste0(nm,"_",lv,"_vs_",reference)]] <- ss
            assign("ans", value_of_ans, envir = parent.env(environment()))
        }
    }
    add_factor("ethnicity","ETHNIC5",1:5,1,c(.25,.25,.125,.125),c(.25,.125,.125,.125))
    add_factor("marital","ResMarDF",1:6,1)
    add_factor("qualification","EDQUAL5",1:6,1)
    add_factor("income_quintile","eqvinc5",1:5,3)
    add_factor("activity","DVILO3a",1:3,1,c(.125,.25,.125,.125))
    add_factor("tenure","newten",1:3,1)
    add_factor("deprivation_quintile","qimd",1:5,3)
    ## Multiple-response batteries: positive endorsement wins; unanswered entries do
    ## not become no. Omit each battery's explicit 'none' option from the OR.
    fields <- c("Benefits",paste0("Benefit",2:9),paste0("CareBen",1:4),paste0("IncBen",1:6))
    m <- sapply(fields,getv)
    positive <- rowSums(m==1,na.rm=TRUE)>0
    complete <- rowSums(matrix(m %in% c(0,1), nrow=nrow(m)))==ncol(m)
    ans$any_reported_benefit <- spec(as.numeric(positive),!positive & !complete)
    ans
}
