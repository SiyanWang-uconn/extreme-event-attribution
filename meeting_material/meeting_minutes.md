# Meeting Minutes

# 2026/12/30

**Date: 12/30/2026**  
**Time:**

## 1. What We Discussed

### Progress Updates

- Completed Simulations II-A–D for the nonstationary GEV. Examined fitted PIT uniformity and dependence across years, ran a conditional bootstrap pilot, and tested sensitivity to shape, sample size and the GMST trend.
- Compared Bonferroni, Fisher's method and bootstrap minP for combining four seasonal POT diagnostics before applying ForwardStop. Used 9,999 bootstrap refits per fixed threshold.
- Used MLE for both the original fits and bootstrap refits in the GEV and POT analyses.

### Research Results / Materials Presented

- In the baseline GEV simulation, 1.57% of fitted PITs exceeded 0.99, but only one of 709,645 exceeded 0.999. The fitted PITs were dependent within each sample.
- ForwardStop selected $\tau=0.85$ with Fisher's method, 0.8625 with Bonferroni and 0.875 with bootstrap minP. The first quantile with all four individual $p$-values above 0.05 was 0.8875.
- See the 18–28 December weekly report for figures and diagnostic tables.

### Main Discussion Points

- 

### Questions and Concerns

- How much does the choice of estimator affect the upper tail of fitted PITs?
- Which rule should guide threshold selection when the within-season gap test still flags a problem at $\tau=0.875$?

## 2. What We Decided

### Decisions

- 

### Advisor’s Feedback and Recommendations

- 

### Changes to the Research Plan or Methods

- 

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
|  |  |  |  |
|  |  |  |  |
|  |  |  |  |

# 2026/12/18

**Date: 12/18/2026**  
**Time: 9AM**

## 1. What We Discussed

### Progress Updates

- Justify $\tau=0.9$ is the best quantile on threshold selection
- Verified on stationary circumstance, PIT of estimated parameters GEV distribution can asymptotically follow uniform
distribution.
- Added more covariates. ENSO, drought index, while no significant improvement on end points.


### Research Results / Materials Presented

- See weekly report 12-18.

### Main Discussion Points

- 

### Questions and Concerns

- 


## 2. What We Decided

### Decisions

- Analyze if PIT of non-stationary GEV can still follow uniform distribution.
- The $\tau$ selection now only consider ForwardStop on AD test results, but we considered more index. Should consider them in ForwardStop, find a way combining the p-value.
- Also, do as many bootstrap as possible on p-value.
- Consider different drought and ENSO index. (SOI index)

### Advisor’s Feedback and Recommendations

- Understand how fitting GPD distribution can impact the parameter estimation of GEV.
- Use less AI tools and understand the details of code.

### Changes to the Research Plan or Methods

- How could the upper endpoint can be higher?

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Have more covariate index in model  | Siyan  | ASAP |-ing |
| Combining p-value on Forward-Stop | Siyan | this week | |
| target paper submission on 2027/03 | Siyan | long term | gaining data |


# 2026/12/03

**Date: 12/03/2026**  
**Time: 9AM**

## 1. What We Discussed

### Progress Updates

- Compared annual GEV and seasonal POT upper bounds and fitted a GEV model with GMST in both location and log-scale.
- Ran bootstrap goodness-of-fit tests and a small simulation to check the KS test.
- Reviewed the GEV and POT MCMC chains and compared the POT implementation with Smith's original code.
  : Converge.


### Research Results / Materials Presented

- The November 28 report showed that the GEV and POT upper bounds fitted through 2020 were 34.73 °C and 36.02 °C, respectively. The 2021 maximum was 39.52 °C.
- Adding GMST to log-scale lowered the GEV upper bound to 34.56 °C. None of the three bootstrap tests rejected either GEV model at 5% for 1950–2020.
- The POT chains mixed more slowly than the GEV chains. Rare-event probability estimates remained imprecise.

### Main Discussion Points

- 

### Questions and Concerns

Open questions before the meeting

- Why did neither GEV model show significant lack of fit when both upper bounds fell below the 2021 maximum?
- How much does using 121 versus 365 days per year affect the POT results?
- How should we choose the quantile level for a seasonally varying POT threshold?

## 2. What We Decided

### Decisions

- 

### Advisor’s Feedback and Recommendations

- Advisor is concerning the reasonability of the PIT process in GOF.
- Why choosing the $\tau=0.9$ as the quantile in threshold selection. Check reasonability or justify.
- Try more covariates.

### Changes to the Research Plan or Methods

- How could the upper endpoint can be higher?

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Have more covariate in model  | Siyan  | ASAP |-ing |
| Justify 0.9 | Siyan | this week | |
| target paper submission on 2027/03 | Siyan | long term | gaining data |

# 2026/11/19
**Date: 11/19/2026**  
**Time: 9AM**  


## 1. What We Discussed

### Progress Updates

- Reproduction of Smith's work, including his GEV approach and POT approach.
  1. The result is slightly different, consider the data difference.
  2. When not include 2021 temperature in fitting the traditional MLE method's result have the upper bound
  still lower than the event (2021) TXx in both approach.
  3. Use Bayesian method which set prior as uniform and MCMC, the upper bound can cover the event
  but should consider if the result is convincing. 
  4. The choice of threshold is different by time, depend on day-of-year and year.
- Workflow produced, recording the done work and on-go work.


### Research Results / Materials Presented

-  POT approach on PNW heatwave data (ERA5 only), the reproduction on Smith's results. 

### Main Discussion Points

- The results of reproduction.

### Questions and Concerns

- 

## 2. What We Decided

### Decisions

- Probably change the question to "Given the weather situation like this one, how much hotter did human influence make this ".

### Advisor’s Feedback and Recommendations

- Add comparison on the upper bound between GEV approach and POT approach for showing update.
- In the structure of Smith's model, GMST is added as a time covariant in location parameter ($\mu$),
consider in adding in $\sigma$ and $\xi$
- Do GoF?
- For MCMC, check trace plot and convergence on each chain.
- Do model selection, see if we should include more covariant. (Method in zhang2024leveraging).


### Changes to the Research Plan or Methods

- See Feedback and Recommendation.

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Upadate the fitting model  | Siyan  | ASAP |-ing |
| Change the question and explore on that | Siyan | this week | |
| target paper submission on 2027/03 | Siyan | long term | gaining data |
|  |  |  | |

# 2026/11/12
**Date: 11/12/2026**  
**Time: 1:30PM**  


## 1. What We Discussed

### Progress Updates

- POT approach first trial. Selected each year's data from May15 to Sept15 and only kept over 30C records,
 use 0.9 quatile of this part of data. 0.9 quatile work as the threshold. 
- Produce RR and FAR. The counterfactual choose still as 1951-like climate (use only GMST as the index)
- Read the paper paciorek2018quantifying. It's a paper about analysis the RR and FAR when not account the event itself in 
 fitting


### Research Results / Materials Presented

-  POT approach on PNW heatwave data (ERA5 and CPC)

### Main Discussion Points

- 

### Questions and Concerns

- 

## 2. What We Decided

### Decisions

- Probabaly change the question to "Given the weather situation like this one, how much hotter did human influence make this ".

### Advisor’s Feedback and Recommendations

- The current POT approach might not be appropriate. The data includes in fitting is too few.
 Should check Smith's methos in this book chapter, and reproduce it.


### Changes to the Research Plan or Methods

- Should organize a workflow for storing what has been done and what to do next in this
 PNW heatwaves project.
- Reproduce Smith's work. He includes MLE and Bayes approach in two methods, understand what he is doing.
- Read Bader2019automated for checking if the choice of threshold appropriate.
- How is the threshold good for nonstationary?


## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Reproduce Smith's work  | Siyan  | ASAP |-ing |
| Change the question and explore on that | Siyan | this week | |
| target paper submission on 2027/03 | Siyan | long term | gaining data |
|  |  |  | |

# 2026/10/28

**Date: 10/28/2026**  
**Time: 1:30PM**  


## 1. What We Discussed

### Progress Updates

- Got PNW heatwave from ERA5, CPC and Berkeley Earth.
- Produce RR and FAR on data, threshold chose as the 2021 tmax.
- Produce anomaly return period vs. temperature smooth plot on 2021 like climate and 1951 climate 


### Research Results / Materials Presented

- 

### Main Discussion Points

- 

### Questions and Concerns

- What is the GMST anomaly table generated from? What is their standard?
- Use transformation (eg. log) on FAR calculation?
- To ensure the non-stationary approach usage, use test to see if the trend exists.


## 2. What We Decided

### Decisions

- Read Smith's book chapter "Detection and Attribution of Extreme Weather Events: A Statistical Review" 
carefully. Especially the example on PNW heatwaves. Consider if there is other things we can do.
- Get Pakistan rainfall data

### Advisor’s Feedback and Recommendations

- **First approach:** Still Block maximum, consider Top3 tmax each year, which provide more data.
- **Second approach:** POT approach. That comes a important question, for non-stationary data, how to determine the threshold for each year? And **Declustering** is needed here.
- Keep on literature, especially the papers shared by advisor. And `Storyline`.


### Changes to the Research Plan or Methods

- 

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Keep on PNW heatwave analysis  | Siyan  | ASAP |-ing |
| Get Pakistan rainfall data | Siyan | this week | |
| target paper submission on 2027/03 | Siyan | long term | gaining data |
|  |  |  | |



# 2026/10/22

**Date: 10/22/2026**  
**Time: 9AM**  


## 1. What We Discussed

### Progress Updates

- Checked WCRP project file and data source.
- Read paciorek2018quantify and reproduce its simulation study.
- Read a spatial-temporal paper `dell2025flexible` and presented it in class. 


### Research Results / Materials Presented

- 

### Main Discussion Points

- How to get data by using their py script and the use of ai.

### Questions and Concerns

- 


## 2. What We Decided

### Decisions

- Get data ASAP.


### Advisor’s Feedback and Recommendations

- Know better about the use of Git command. 
- Get data and be familiar with python script.


### Changes to the Research Plan or Methods

- 

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| get PNW heat extreme data  | Siyan  | ASAP |-ing |
| target paper submission on 2027/03 | Siyan |  | gaining data |
|  |  |  | |




# 2026/10/15
**Date: 10/15/2026**  
**Time: 9AM**  


## 1. What We Discussed

### Progress Updates

- Tutorial paper frame update.introduction updated, but content not very much change.

- Read a few paper about the nonstationary data, thinking about the choice of counterfactual.

- Include PN/PNS/PS in draft, adding flavor of causal inference,not sure if that is appropriate.

-

### Research Results / Materials Presented

- 

### Main Discussion Points

- Target 27/03/15 paper submission deadline of WCRP EPESC PNW heatwave.
- Non stationary data dealing
  1. cheng2014non: get to know **how they calculate non stationary return period**, including the
  notation $\widetilde{T}$, $\widetilde{\mu}$ in formula.
  2. mentaschi2016transformed is not statistical, ignore it.
- Counterfactual world choice: consider 1951(global warming starts)
- Use of bayes



### Questions and Concerns

- 


## 2. What We Decided

### Decisions

- **Turn to PNW heatwave, following the guideline of data collection for data. Use previous code.**
- **Read paciorek2018quantifying carefully.**

### Advisor’s Feedback and Recommendations

- A useful R package `nimble` for bayes.
- For literature, glance buschow2024reconciling for what is `storyline`.


### Changes to the Research Plan or Methods

- 

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Do PNW heatwave  | Siyan  | ASAP | Not started |
| Read paciorek2018quantifying | Siyan |  | Not started |
|  |  |  | |


# 2026/10/8

**Date: 10/8/2026**  
**Time: 9AM**  


## 1. What We Discussed

### Progress Updates

- Tutorial paper draft
- Add up goodness-of-fit check

### Research Results / Materials Presented

- 

### Main Discussion Points

- Adjustment of paper
- Next step priority is getting the data about Pakistan flood.
- 

### Questions and Concerns

- What other way we can use to dealing non-stationary data?
- How to deal with return level under non-stationary data?
- If the KS test appropriate in this non-stationary example?
- Is Ljung-box test appropriate here?
- Probably we can include the introduction of PN, PNS,PS such causal concept in this paper.(Siyan thoughts)


## 2. What We Decided

### Decisions

- **First priority**: Get data from WCRP about Pakistan flood.
- Paper:
  1. Do not include fig7 in our paper, as this is what they have done.
  2. Adjust the frame: intro->set up(data glance, raise up problem et al.)->method(notation,theory)->results
  3. Intro should answer 3 question: Why important? What has been done? What's new (create a step-by-step turoial paper,
  make the cutting edge method accessible)?
- Repo:
  1. Use makefile tool.
  2. Adjust bib file(At least have a glance about the literature).


### Advisor’s Feedback and Recommendations

- Above
- Think about what could be counterfactual? The combination of causal inference and extreme value theory is less 
crowded, we should catch that.



### Changes to the Research Plan or Methods

- **First priority**: Get data from WCRP about Pakistan flood. Try to applied the same method in this data.

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Get data  | Siyan  | ASAP | Not started |
| Update bib| Siyan |  | Not started |
| Update paper | Siyan |  | Not started |


# 2026/09/24


**Date: 09/24/2026**  
**Time: 9AM**  


## 1. What We Discussed

### Progress Updates

- Reproduce WWA EU 2026 heatwave report

### Research Results / Materials Presented

- 

### Main Discussion Points

- What is the fig 7 ploting.
- What is the raw data looks like.
- Is the GMST by year?

### Questions and Concerns

- 

## 2. What We Decided

### Decisions

- Write a tutorial paper on 2026 EU heatwave. Apply Naveau's methods

### Advisor’s Feedback and Recommendations

- Put slides to meeting material folder.
- Understand fingerprinting: 1. ma2023optimal for process and concept 2. lau2023extreme for the combination of it and EVT. 3. li2026adaptable for methodology on fingerprinting
- Read fingerprinting paper and ready to present.
- Understand code and reproduce, including the plot

### Changes to the Research Plan or Methods

- Target a tutorial paper.

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Reproduce code  | Siyan  | This week | Not started |
| Read paper | Siyan |  | Not started |
| Write manuscript | Siyan |  | Not started |



# 2026/09/10

**Date: 2026/09/10**  
**Time: 9AM**  

## 1. What We Discussed

### Progress Updates

- Understood fingerprint-based detection and attribution methods.
- Read and summarized Naveau et al. (2020) on extreme event attribution.
- Found the topic (2026 European heat wave) for case study and its relative reports.
- Prepared slides for the research meeting.

### Research Results / Materials Presented

- 0910slides

### Main Discussion Points

- 

### Questions and Concerns

- Did the 2026 WWA report use non-parameter counting on counterfactual world?

## 2. What We Decided

### Decisions

- Keep going on the reproduction of WWA 2026 EU heatwave report (**Primary**).
- Read Yan's 2023 fingerprinting paper, understand fingerprinting. When applicable, 
read JASA paper on combination of fingerprinting & EVT
- Read Hannart et. al work at 2016 about counterfactual causality (Digest definition of PN/PNS/PS).


### Advisor’s Feedback and Recommendations

- Be familiar with the Journal rank, so choose the influence paper.
- Remember people's name when referring their work.
- Be careful of notation, be consistent.
- Understand the calculation of nan-parameter event counting in counterfactual world.


### Changes to the Research Plan or Methods

- Probably we can step into the bivariate  Extreme Value Theory in the future.



## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Reproduce WWA 2026 EU heatwave report  | Siyan | This week | -ing |
|  Read Yan's 2023 fingerprinting paper | Siyan |  | Not started |
|  Read Hannart et. al 2016| Siyan |  | Not started |




# 2026/09/03

**Date: 2026/09/03**  
**Time: 9AM**  


## 1. What We Discussed

### Progress Updates

- Update repo bib
- Read Naveau2020.
- Check Min 2011's work wether attribution or not.
- Understand how to calculate PR(RR) FAR


### Research Results / Materials Presented

- 

### Main Discussion Points

- 

### Questions and Concerns

  - Is the "optimal fingerprinting" usually used in long-term trend attribution? For example: the one signal model for ANT is said to be $\mathbf{y}_{\mathrm{obs}} = \beta_{ANT} \mathbf{x_{ANT}} + \varepsilon$ 
  So that is different with problistic attribution?

  - 


## 2. What We Decided

### Decisions

- No pdf in git repo, onlt the source file.
- Use bibtex tool sort reference.bib
- Understand fingerprinting methods(concept) not only in extreme topics.
- Find data and get hands on EEA, probabily make it a course project/case study *(Aim for this semester)*.
- Try to reproduce pepople's work.
- Next week: Present Naveau's paper.


### Advisor’s Feedback and Recommendations

- For question: Yes, and that is not our aim
- 

### Changes to the Research Plan or Methods

- Write a review paper at the end of semester.

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Figure out tex environment  | Siyan | ASAP | Done |
| Review paper | Siyan | This wwek | -ing |
| Understand fingerprinting | Siyan | This week | Done |

## Next Meeting

**Date:**  

**Topics for the next meeting:**

- 
- 



# 2026/08/21

**Date: 2026/08/21**  
**Time: 4 pm**  
**Attendees: Siyan Wang & Dr. Jun Yan**  
**Meeting Topic:**  

## 1. What We Discussed

### Progress Updates

- Read paper *Statistical method for extreme event Attribution in climate Science* Section 5 *Statistical Method*

### Research Results / Materials Presented

- Review paper: *Detection and attribution of climate extremes in the observed record*

### Main Discussion Points

- See decision.

### Questions and Concerns

- In Easterling et al. paper, check if Min 2011 really used Extreme data/distribution.
- Do we have newer review (later than 2020) in EEA ?

## 2. What We Decided

### Decisions

- Read Naveau et al. paper carefully and closely.
- Find a dataset and apply all the concept (PR,FAR) to understand them better, ie, connect to real world issue.
- Think about how to apply casual inference in EEA (find relative papers).
- Find several paper related to the newest Extreme problem (Texas snowstorm, heatwave, ie temperature ) and learn from it.

### Advisor’s Feedback and Recommendations

- Keep only one file for meeting minutes.
- For repository:
  1. Cite all paper I have read (or will read) in a bib file and have each link (bibkey) to the the specific paper (on repo?).
  2. Named all reference by small name.
  3. Never use git add .
  4. Pronounce every word correctly without hesitation.


### Changes to the Research Plan or Methods

- Weekly meeting time change to every Thursday Morning 9AM.

## 3. What to Do Next

| Action Item | Responsible Person | Deadline | Status |
|---|---|---|---|
| Organize tex environment | Me | ASAP |  |
| Read Naveau et al. paper | Me | Before next meeting  | ing |
| Read every word appropriate | Me  | Before next meeting  | ing |


## Next Meeting

**Date: 2026/09/03 (Recur every week)**  

**Topics for the next meeting:**

- 

# 2026/08/14

**Date: 2026/08/14**  
**Time: 4 pm**  
**Attendees: Siyan & Dr.Jun Yan**  
**Meeting Topic: Extreme events attribution meeting No.3**  

## 1. What We Discussed

### Progress Updates

- Gathered  15 papers on this field, including review, methodology and application papers.
- Created a github repository
- Uploaded all papers on to the repo, named them by year_author_topic_category

### Research Results / Materials Presented

- Review paper: *Detection and attribution of climate extremes in the observed record*

### Main Discussion Points

- Understanding FAR(Fraction Attribution Risk)

- 3 kinds of model structure:

   1. Both the response and explanatory information are derived from observations.

   2. The observed response $Y_{\text{obs}}$ is compared with fingerprints estimated from climate model simulations ($X_{\text{simulated}}$).

   3. Simulations are used to construct a counterfactual climate and estimate changes in the probability of an extreme event.

- Discussed several data-quality issues:
  - Long-term station records may be affected by station changes, urbanization, and other sources of inhomogeneity.
  - The homogeneity of observational records must be evaluated before trend analysis.
  - Spatial coverage of observations is often incomplete.
  - Monte Carlo techniques can be used to account for incomplete spatial coverage, although they may not always be necessary.
  - Estimates of extremes from different reanalysis products can differ substantially at the same location.

- Discussed spatial aggregation:
  - Aggregating data over larger regions can produce more statistically significant results.
  - However, increased statistical significance does not necessarily mean that the result is scientifically meaningful.

- Discussed the datasets and climate indices used in detection studies:
  - **HadEX2** is a gridded observational dataset of climate-extreme indices.
  - **GHCNDEX** is also an observational dataset rather than a simulated dataset.
  - Climate model simulations are obtained from sources such as **CMIP**.

- Discussed statistical methods for detecting changes in climate extremes:
  - A nonparametric approach based on Kendall’s tau can be used to estimate trends.
  - The generalized extreme value (**GEV**) distribution is used to model the tails of atmospheric variables.
  - Uncertainty must be considered when estimating trends and extreme-value distributions.

- Discussed temperature-extreme indices, including:
  - **TXx:** Annual maximum of daily maximum temperature
  - **TNn:** Annual minimum of daily minimum temperature

### Questions and Concerns

- Can an attribution analysis be conducted entirely using observational data?
- How is the counterfactual climate constructed when it cannot be directly observed?
- How can causal inference methods contribute to extreme climate event attribution?
- What are the main statistical limitations of current attribution methods?

## 2. What We Decided

### Decisions

- Use presentation tool for presenting paper, ie, slides.

- Read the review paper on *Annual Review of Stats and App* at 2017 *Statistical method for extreme event Attribution in climate Science* and all of its reference.

- Make a better repository, referring the framework in Dr. Jun's Book.

- Write a small review paper in this topic



## 3. What to Do Next

Referring Section 2 Decisions

## Next Meeting

**Date: 2026/8/21**  

**Topics for the next meeting:**

- Finish the presentation of the current paper
- Present Statistical method review paper.
