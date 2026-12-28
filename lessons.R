# Part of the Epicanvas R engine. Copyright (C) 2026 CodeSculpt.
# SPDX-License-Identifier: GPL-2.0-or-later
# Free software under the GNU General Public License, version 2 or any later version, without any warranty.
# See COPYING and README.md, which also says that what the engine writes for you is yours.

# Copyright (c) Epicanvas. All rights reserved.
# Short lessons for the Learn tab. Every number shown to the learner comes from a run of the method, and every
# number quoted in the text is listed under `quoted` and compared with that run in tests/parts/lessons.R.
.lessons <- local({  # the helpers stay in here: several method files use short names such as num
say <- function(...) list(kind = "say", text = paste0(...))
see <- function(method, params, show, data = NULL, quoted = list()) list(kind = "run", method = method, params = params, show = show, data = data, quoted = quoted)
see_example <- function(method, show, ..., without = NULL, quoted = list()) { w <- .worked[[method]]; p <- utils::modifyList(w$params, list(...)); p[without] <- NULL; see(method, p, show, w$data, quoted) }
ask <- function(q, options, right, why) list(kind = "ask", q = q, options = as.list(options), right = right, why = why)
num <- function(table, row, col, value, digits) list(table = table, row = row, col = col, value = value, digits = digits)
lesson <- function(id, title, about, ..., open) list(id = id, title = title, about = about, steps = list(...), open = open)

list(
  lesson("ratios", "Risk ratios and odds ratios", "Two ways to compare groups, and when they disagree",
    say("A hospital recorded 189 births. Some mothers smoked in pregnancy, and some babies weighed less than 2,500 g. Start with the table of who had what."),
    see_example("desc.2by2", c("Counts", "Measures"), without = "stratum", quoted = list(num("Counts", "^exposed", "risk (%)", 40.5, 1), num("Counts", "^unexposed", "risk (%)", 25.2, 1), num("Measures", "^Risk ratio", "estimate", 1.61, 2), num("Measures", "^Odds ratio", "estimate", 2.02, 2))),
    say("The risk was 40.5% in smokers and 25.2% in non-smokers. Divide one by the other and you get the risk ratio, 1.61. The odds ratio compares odds instead: 30 to 44 against 29 to 86, which gives 2.02."),
    ask("Why is the odds ratio further from 1 than the risk ratio here?", c("Low birth weight is common in these data", "The sample is small", "Smoking was measured badly"), 1, "Odds and risks are nearly the same when an event is rare. Here almost a third of the babies were small, so the odds are much larger than the risks and the odds ratio overstates the risk ratio."),
    ask("Suppose the risks were 4.0% and 2.5%, still a risk ratio of 1.6. What would the odds ratio be?", c("About 1.6", "About 2.0", "About 2.6"), 1, "0.040/0.960 divided by 0.025/0.975 is 1.63. With rare events the two agree, which is why a case-control study of a rare disease can report an odds ratio and read it as a risk ratio."),
    say("The risk difference tells a third story: about 15 more small babies for every 100 mothers who smoke. Report a ratio and a difference together. A ratio alone hides how common the problem is."), open = "desc.2by2"),

  lesson("chance", "Chance and confidence intervals", "What happens if you could run the same study many times",
    say("You will never repeat your study 1,000 times, but a computer can. Here the truth is fixed: the exposure raises the risk by 10 percentage points. Each simulated study draws new people."),
    see("learn.sampling", list(), "Across repetitions", quoted = list(num("Across", "^True risk difference", "value", 0.1, 1))),
    say("The studies are all done well, and they still disagree. On average they are right. About 95% of their confidence intervals contain the truth, and that is what the 95% means."),
    ask("Your study gives a risk difference of 8 points with a 95% confidence interval from -2 to 18. Which reading is right?", c("There is a 95% chance that the exposure has no effect", "The data fit anything from a small benefit to a large harm", "The exposure does nothing, because the interval includes 0"), 2, "The interval lists the effects your data are compatible with. It includes 0, and it also includes 18. A wide interval means you have not learned enough. It does not show that there is no effect."),
    ask("In the simulation, only some of the studies reached p < 0.05, though the effect was real in all of them. What would raise that share?", c("More people in each study", "A 99% interval", "Repeating the analysis with other software"), 1, "The share of studies that detect a real effect is the power. It rises with the number of people. A 99% interval would make it fall."), open = "learn.sampling"),

  lesson("confounding", "Confounding", "How a third factor can hide an effect or create one",
    say("Return to smoking and low birth weight, now split by the race recorded for the mother. In these data it stands for social conditions and access to care more than for biology."),
    see_example("desc.2by2", c("Measures", "Stratum"), quoted = list(num("Measures", "^Risk ratio \\(crude\\)", "estimate", 1.61, 2), num("Measures", "^Risk ratio \\(M-H\\)", "estimate", 2.15, 2))),
    say("The crude risk ratio is 1.61. Compare mothers only with others in the same group, then combine the answers, and it becomes 2.15 (the Mantel-Haenszel risk ratio)."),
    ask("What did confounding do to the crude estimate?", c("It made the effect look larger than it is", "It hid part of the effect", "Nothing, because both numbers are above 1"), 2, "White mothers smoked most often, 54% against 18% in the group recorded as other, and had fewer small babies to begin with. Mixing the groups gave smokers a head start, so the crude ratio is too close to 1."),
    say("Three things make a confounder. It is linked to the exposure, it affects the outcome, and it is not a step on the way from one to the other. The next simulation has no real effect at all: the true risk ratio is 1."),
    see("learn.confounding", list(), "Crude against adjusted", quoted = list(num("Crude", "^Truth", "risk ratio", 1, 0))),
    ask("A p-value for the difference between the crude and adjusted ratio was not shown. Why not?", c("Confounding is a bias, and a test for chance cannot tell you about it", "The sample was too small for a test", "The software forgot it"), 1, "Choose confounders from what you know about causes, before you look at results. A significance test answers a different question."), open = "learn.confounding"),

  lesson("regression", "Reading a regression table", "One model, several variables, and what each number means",
    say("Stratifying works for one or two confounders. A regression model handles more. This logistic model has smoking, age, the mother's weight in pounds and race together."),
    see_example("reg.glm", "Estimates", quoted = list(num("Estimates", "^smoke", "odds ratio", 2.87, 2), num("Estimates", "^smoke", "lower", 1.36, 2), num("Estimates", "^smoke", "upper", 6.05, 2), num("Estimates", "^lwt", "odds ratio", 0.988, 3))),
    ask("What does the odds ratio of 2.87 for smoking say?", c("Smokers have 2.87 times the risk of non-smokers", "Among mothers alike in age, weight and race, smokers have 2.87 times the odds", "Smoking explains 2.87% of low birth weight"), 2, "Each odds ratio compares two people who differ in that variable and are alike in the others in the model. It is a ratio of odds, and low birth weight is common here, so it is larger than the risk ratio."),
    ask("The odds ratio for the mother's weight is 0.988. Does weight matter?", c("No, because it is almost 1", "It may: 0.988 is for a single pound", "Yes, because every variable in a model matters"), 2, "The number is per unit, and a pound is small. For 20 pounds it is 0.988 multiplied by itself 20 times, about 0.78. Always check the unit before you call an effect small."),
    say("The table shows several odds ratios, but the model was built to answer one question, about smoking. The odds ratio for race is not the effect of race: smoking and weight, which come after it, are held fixed. Reading every row as a causal effect is known as the Table 2 fallacy."), open = "reg.glm"),

  lesson("diagrams", "What to adjust for", "Confounders, mediators and colliders in a causal diagram",
    say("Adjusting for more variables is not always better. A diagram shows which ones help. This one says that poverty and age affect both smoking and birth weight, and that smoking also acts by reducing weight gain."),
    see_example("causal.dag", c("Role", "Minimal"), quoted = list()),
    ask("You want the total effect of smoking on birth weight. Which variables do you adjust for?", c("Age and poverty", "Age, poverty and weight gain", "Weight gain only"), 1, "Age and poverty are common causes, so they confound. Weight gain is on the path from smoking to birth weight. Adjusting for it would remove part of the effect you want to measure."),
    say("The third kind of variable is the collider, which is caused by both the exposure and the outcome. In this simulation the two are unrelated, but each makes a person more likely to be in the study."),
    see("learn.collider", list(), "Association", quoted = list()),
    ask("Among the people selected, the exposure looks protective. What created that?", c("Chance", "Looking only at people selected by a common effect of both", "A confounder that was not measured"), 2, "If you know that someone was selected and that they do not have the disease, the exposure becomes the likelier reason. The two are linked inside the study and nowhere else. Hospital patients, volunteers and survivors are selected groups of this kind."), open = "causal.dag"),

  lesson("survival", "Time to an event", "Follow-up that ends early, survival curves and hazard ratios",
    say("228 people with advanced lung cancer were followed. 165 died. For the other 63 we know only that they were alive when last seen, which is called censoring."),
    ask("What should you do with the 63?", c("Leave them out", "Count them as survivors to the end of the study", "Count them as at risk until they were last seen"), 3, "Leaving them out makes survival look too short. Calling them survivors makes it look too long. The Kaplan-Meier method uses exactly what is known: they were alive up to that day."),
    see_example("surv.km", c("Survival", "Summary", "Comparison"), quoted = list(num("Summary", "^male", "median survival", 270, 0), num("Summary", "^female", "median survival", 426, 0))),
    say("Half of the men had died by day 270, and half of the women by day 426. A Cox model turns the comparison into one number, the hazard ratio."),
    see_example("surv.cox", c("Hazard ratios", "proportional"), preds = "sex", quoted = list(num("Hazard ratios", "^sex", "hazard ratio", 0.59, 2))),
    ask("The hazard ratio for women is 0.59. What does it mean?", c("Women live 59% longer", "At any time, women still alive die at 59% of the rate of men still alive", "59% of the women survived"), 2, "It compares rates among those still at risk. It assumes that the ratio is the same at every time, so check that assumption and give a difference in survival time as well."), open = "surv.km"),

  lesson("outbreak", "Finding the source of an outbreak", "The church supper in Oswego, 1940",
    say("On 18 April 1940 people ate supper at a church in Oswego County, New York. 46 of the 75 people interviewed fell ill with vomiting and diarrhoea. First ask when it began."),
    see_example("desc.epicurve", "Epidemic curve"),
    ask("The cases rise and fall within hours. What does this shape suggest?", c("One shared source", "Spread from person to person", "A seasonal illness"), 1, "A single steep peak means that people were exposed at about the same time. Spread between people gives waves, each one an incubation period after the last."),
    say("Next, compare people who ate each food with people who did not."),
    see_example("desc.attack", "attack rates", quoted = list(num("attack", "^vanilla", "attack rate % (exposed)", 79.63, 2), num("attack", "^vanilla", "attack rate % (unexposed)", 14.29, 2), num("attack", "^vanilla", "risk ratio", 5.57, 2), num("attack", "^baked", "attack rate % (exposed)", 63.04, 2), num("attack", "^baked", "attack rate % (unexposed)", 58.62, 2))),
    ask("63% of the people who ate baked ham fell ill. Why is ham not the main suspect?", c("63% is not high enough", "People who did not eat ham fell ill almost as often", "Ham is cooked"), 2, "An attack rate means little alone. For ham it was 63% against 59%. For vanilla ice cream it was 80% against 14%, a risk ratio of 5.6. The ice cream was the likely source."),
    ask("Three people fell ill without eating the vanilla ice cream. Does that clear it?", c("Yes", "No"), 2, "People forget what they ate, a spoon moves from one dish to another, and some illness has another cause. A few exceptions are normal. Laboratory evidence would settle it."), open = "desc.attack"),

  lesson("tests", "What a positive test means", "Sensitivity, specificity and how common the disease is",
    say("500 people had a rapid test and a culture, which is taken as the truth. 120 had the infection."),
    see_example("clin.tests", c("against", "Accuracy"), quoted = list(num("Accuracy", "^Sensitivity", "estimate", 0.85, 2), num("Accuracy", "^Specificity", "estimate", 0.94, 2), num("Accuracy", "^Positive predictive", "estimate", 0.82, 2))),
    say("The test finds 85% of the infections (sensitivity) and is negative in 94% of people without one (specificity). Of the people who test positive, 82% are infected (positive predictive value)."),
    ask("You use the same test to screen a town where 1% are infected. What share of positive tests will be true?", c("About 82%", "About 50%", "About 12%"), 3, "Take 10,000 people. 100 are infected and 85 of them test positive. Of the 9,900 others, 6% also test positive, which is about 599. So 85 of 684 positives are true, or 12%."),
    ask("Which of these moves with how common the disease is?", c("The predictive values", "Sensitivity", "Specificity"), 1, "Predictive values from a clinic do not carry over to a screening programme. Sensitivity and specificity hold up better, though they too can change if the new patients are milder or have other conditions."), open = "clin.tests"),

  lesson("standard", "Comparing populations of different ages", "Crude rates, adjusted rates and why they part",
    say("Two regions report deaths for the same year. These numbers are made up for practice."),
    see_example("desc.direct", c("Crude", "Directly"), quoted = list(num("Crude", "^North", "rate", 9.2, 1), num("Crude", "^South", "rate", 21.5, 1), num("Directly", "^North", "rate", 14.3, 1), num("Directly", "^South", "rate", 15.3, 1))),
    say("The crude death rate in the South is more than twice that in the North, 21.5 against 9.2 per 1,000. Give both regions the same age structure and the rates are 15.3 and 14.3."),
    ask("What explains most of the crude gap?", c("Worse health care in the South", "The South has an older population", "Chance"), 2, "Older people die at higher rates everywhere. The South has more of them. Once age is equal, the difference is about 7%."),
    ask("Can you quote the adjusted 15.3 per 1,000 as the number of deaths the South should plan for?", c("Yes, it is more accurate", "No, use the crude rate for that"), 2, "The crude rate is what happened. An adjusted rate is a tool for comparison, and it changes with the standard population you choose. State which one you used."), open = "desc.direct"),

  lesson("size", "How many people do you need?", "Sample size and the smallest effect worth finding",
    say("You expect the outcome in 25% of the unexposed and want to be able to detect 40% in the exposed, with 80% power."),
    see_example("design.ss_cohort", "Sample size", attrition = 0, quoted = list(num("Sample size", "^Exposed", "needed for analysis", 152, 0), num("Sample size", "^Total", "needed for analysis", 304, 0))),
    ask("Now suppose the exposed risk is 30%, so the difference is 5 points and not 15. How does the sample change?", c("It grows about three times", "It grows about eight times", "It stays the same"), 2, "The sample grows with the square of what you ask for. A difference one third the size needs roughly nine times as many people. The exact figure here is a little over eight."),
    see("design.ss_cohort", list(p1 = 0.3, p0 = 0.25, power = 0.8, attrition = 0), "Sample size", quoted = list(num("Sample size", "^Exposed", "needed for analysis", 1251, 0))),
    ask("How should you choose the difference to put in?", c("The one a pilot study happened to show", "The smallest difference that would change what people do", "The one that gives a sample you can afford"), 2, "A pilot is too small to tell you the effect. Working backwards from the budget gives a study that can only detect effects too large to be true. Ask what difference would matter."), open = "design.ss_cohort"),

  lesson("missing", "Missing data", "What you lose when you drop incomplete rows",
    say("A small survey teaches this well: 25 people, four variables. Most software quietly drops every row with a gap."),
    see_example("data.missing", c("Missing values by", "patterns"), quoted = list(num("patterns", "^13$", "n missing", 0, 0))),
    say("Only 13 of the 25 people are complete. The pattern table shows which variables go missing together."),
    ask("When is it safe to analyse only the complete rows?", c("When less than half are incomplete", "When the chance of being incomplete does not depend on the outcome, given the variables in the model", "Never"), 2, "If so, the estimates are unbiased and only precision is lost. If people with worse outcomes are more often incomplete, the estimates are biased, and collecting more of the same data does not help."),
    ask("Multiple imputation fills each gap several times and combines the results. Why not fill each gap once with the average?", c("It takes longer", "It would treat a guess as if it had been measured"), 2, "One average makes the data look less varied than they are, so the intervals come out too narrow. Several different draws keep the doubt about the missing values in the final interval."), open = "data.impute"),

  lesson("evidence", "Pooling studies", "What a meta-analysis says, and what the average hides",
    say("Thirteen trials tested the BCG vaccine against tuberculosis. Each row of the plot is one trial."),
    see_example("meta.analysis", c("Forest", "Pooled", "Heterogeneity"), without = "mod", quoted = list(num("Pooled", "^Random", "estimate", 0.49, 2), num("Heterogeneity", "^I squared", "value", 92, 0), num("Heterogeneity", "lower$", "value", 0.14, 2), num("Heterogeneity", "upper$", "value", 1.76, 2))),
    say("On average the vaccine roughly halves the risk: the pooled risk ratio is 0.49. But the trials differ far more than chance allows, with an I squared of 92%."),
    ask("The 95% prediction interval runs from 0.14 to 1.76. What does it add?", c("It shows the vaccine does not work", "In a new setting the effect could be large, or there could be none", "It is a more careful version of the confidence interval"), 2, "The confidence interval is about the average over settings. The prediction interval is about the next setting. Here the settings differ so much that the average is a poor guide to any one of them."),
    say("So ask why the trials differ. Adding the distance from the equator explains much of it: protection was stronger further away. Trials differ in many ways at once, so treat that as a lead to follow up."), open = "meta.analysis"))
})

lessons_list <- function() lapply(.lessons, function(l) { l$steps <- lapply(l$steps, function(s) if (s$kind == "run") list(kind = "run", method = s$method, title = .E$methods[[s$method]]$title) else s); l })
# Runs one step. The teaching data stay out of the person's project.
lesson_run <- function(id, step) {
  l <- Filter(function(x) x$id == id, .lessons); if (!length(l)) fail("Unknown lesson: ", id)
  s <- l[[1]]$steps[[step]]; ds <- NULL
  if (!is.null(s$data)) { ds <- paste0(".lesson_", s$data); if (s$data %in% names(.practice)) practice_data(s$data, ds) else data_example(s$data, ds); on.exit(.E$data[[ds]] <- NULL) }
  r <- run_method(s$method, s$params, ds, save = FALSE)
  r$blocks <- Filter(function(b) any(vapply(s$show, function(k) grepl(k, b$title %||% "", ignore.case = TRUE), TRUE)), r$blocks)
  r[c("blocks", "title", "method")]
}
