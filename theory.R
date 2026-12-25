# theory.R -- loaded by app.R (source("theory.R", local = TRUE)). Text only; no statistics here.
# Math uses MathJax 3 ($$...$$ display, \(...\) inline).

mk_theory <- function(title, html) {
  tags$details(class = "math-block", tags$summary(tags$b(title)), HTML(html))
}

THEORY_HTML <- list(

overview = r"---(
<p><b>Null hypothesis.</b> Every draw is an independent, uniformly random selection:
for pool/pick games, an \(m\)-subset of \(\{1,\dots,n\}\) with all \(\binom{n}{m}\) subsets equally likely;
for PROTO, seven i.i.d. digits uniform on \(\{0,\dots,9\}\).</p>
<p><b>Monte Carlo p-value.</b> For a statistic \(T\) (large = more unusual), simulate \(B\) fair datasets of the same size and report
$$\hat p=\frac{1+\#\{b: T_b\ge T_{\rm obs}\}}{B+1}.$$
The "+1" counts the observed data as one possible permutation, so \(\hat p\) is never 0 and stays a valid p-value
(Phipson &amp; Smyth, 2010). The smallest attainable value is \(1/(B+1)\), so raise <i>repetitions</i> if you need tiny p-values.</p>
<p><b>Multiplicity.</b> With \(k\) tests at level 0.05 you expect about \(0.05k\) "significant" results even for a perfectly fair lottery.
Benjamini&ndash;Hochberg (BH) adjusted p-values control the false discovery rate: sort \(p_{(1)}\le\dots\le p_{(k)}\) and set
$$q_{(i)}=\min_{j\ge i}\ \min\!\Big(1,\ \tfrac{k}{j}\,p_{(j)}\Big).$$
BH is exact for independent (or positively dependent) tests. These tests share the same data, so treat \(q\) as exploratory.</p>
<p><b>Interpretation.</b> A small p-value says the data are unusual <i>under the stated fair model</i>. It cannot distinguish bias from
data-entry errors, row-order problems, rule changes or plain chance. A large p-value does not certify fairness.</p>
)---",

gaps = r"---(
<p>Sort the \(m\) drawn numbers \(X_{(1)}<\dots<X_{(m)}\); the adjacent gaps are \(G_i=X_{(i+1)}-X_{(i)}\ge1\).
The statistic here is the minimum gap \(D=\min_i G_i\).</p>
<p><b>Exact law.</b> Requiring all gaps \(\ge k\) and shifting \(Y_i=X_{(i)}-(k-1)(i-1)\) is a bijection onto the \(m\)-subsets of
\(\{1,\dots,n-(k-1)(m-1)\}\), hence
$$P(D\ge k)=\frac{\binom{n-(k-1)(m-1)}{m}}{\binom{n}{m}},\qquad P(D=k)=P(D\ge k)-P(D\ge k+1)$$
(Drakakis, 2005). Examples: LOTTO 6/49 gives \(P(D\ge2)=\binom{44}{6}/\binom{49}{6}\approx0.5048\), so a pair of consecutive numbers appears in about
49.5% of draws; TZOKER 5/45 gives \(P(D\ge2)\approx0.6134\), i.e. about 38.7% of draws contain a consecutive pair.</p>
<p><b>Test.</b> The observed histogram of \(D\) over \(N\) draws is compared with \(N\,P(D=k)\) using Pearson's
\(\chi^2=\sum_k (O_k-E_k)^2/E_k\). Categories with small \(E_k\) make the chi-square reference distribution unreliable, so the p-value is taken from
Monte Carlo simulation of the same statistic.</p>
<p><b>Reading the plot.</b> Blue bars are observed proportions, teal bars are theoretical (fair-model) proportions. Gaps &ge;1 are unavoidable; a shortage of
\(D=1\) (people "avoid" consecutive numbers when picking, but the machine does not) or an excess would be the signal.</p>
)---",

proto_clt = r"---(
<p>One digit \(D\sim U\{0,\dots,9\}\) has \(E[D]=4.5\) and \(\mathrm{Var}(D)=\frac{10^2-1}{12}=8.25\).
For the sum of seven independent digits
$$S=\sum_{j=1}^7 D_j:\quad E[S]=7\cdot4.5=31.5,\qquad \mathrm{Var}(S)=7\cdot8.25=57.75\ (\mathrm{SD}\approx7.60).$$</p>
<p><b>Exact distribution.</b> The purple curve is the exact probability mass function obtained by convolving the digit law seven times,
$$P(S=s)=10^{-7}\sum_{j\ge0}(-1)^j\binom{7}{j}\binom{s-10j+6}{6}.$$
It is symmetric about 31.5, has support 0&ndash;63 and excess kurtosis \(-1.2242/7\approx-0.175\), so it is close to, but slightly flatter than, a normal curve.</p>
<p><b>Mean test.</b> For \(N\) draws the sample mean satisfies \(\bar S_N\approx\mathcal N(31.5,\,57.75/N)\) by the central limit theorem, so
$$Z=\frac{\bar S_N-31.5}{\sqrt{57.75/N}},\qquad p=2\,\Phi(-|Z|).$$
Because the null variance is known exactly, the standard error uses 57.75 rather than the sample variance.</p>
<p><b>Quantile table.</b> Compares empirical quantiles of the observed sums with \(31.5+7.60\,z_q\). Large differences in the tails, not the centre, indicate
that the sums are not behaving like seven fair digits.</p>
)---",

clt_all = r"---(
<p>For a pool/pick game let \(S\) be the sum of the \(m\) numbers drawn without replacement from \(\{1,\dots,n\}\). Then
$$\mu_S=\frac{m(n+1)}{2},\qquad \sigma_S^2=m\,\frac{n^2-1}{12}\cdot\frac{n-m}{n-1}.$$
The last factor is the <b>finite-population correction</b> (FPC): draws without replacement are negatively correlated, so the variance is smaller than for
independent picks. Examples: LOTTO 6/49 \(\mu_S=150,\ \sigma_S^2=1075\); TZOKER 5/45 \(\mu_S=115,\ \sigma_S^2\approx766.7\).</p>
<p><b>Cumulative Z path.</b> $$Z(n)=\frac{\bar S_n-\mu_S}{\sqrt{\sigma_S^2/n}}$$ is recomputed after every draw. Under fairness it behaves like a random walk rescaled to unit variance:
each point is approximately \(\mathcal N(0,1)\), but consecutive points are strongly correlated.</p>
<p><b>Caution.</b> The dashed lines at \(\pm1.96\) are <i>pointwise</i> limits. Over a long path, crossing them at some \(n\) is expected under fairness (the law of the iterated
logarithm lets \(|Z(n)|\) reach about \(\sqrt{2\ln\ln n}\)). The whole-path test (PROTO tab "Whole-path MC envelope") accounts for this; the headline
\(Z_{\rm CLT}\) and p-value use only the final \(N\).</p>
)---",

clt_corrected = r"---(
<p>The plain CLT p-value assumes the sample mean is near-normal and the null variance is right. This tab adds two checks that do not rely on that.</p>
<p><b>Student-t.</b> $$t_{N-1}=\frac{\bar S_N-\mu_S}{s_S/\sqrt N}$$ replaces the theoretical \(\sigma_S\) by the sample SD \(s_S\) and uses \(N-1\) degrees of freedom. It is more cautious
for small \(N\) (heavier tails) and also flags a variance that differs from the fair value.</p>
<p><b>Centered bootstrap.</b> Resample the observed sums with replacement \(B\) times, take each resample mean, centre these means on their own average and measure how often
\(|\bar S^*-\overline{\bar S^*}|\ge|\bar S_N-\mu_S|\). It uses the data's own spread and makes no normality assumption, but it does not impose the fair variance, so the three
p-values answer slightly different questions.</p>
<p><b>Excess kurtosis</b> \(\kappa=\frac1N\sum\big(\tfrac{S_i-\bar S}{s}\big)^4-3\) summarises tail weight; the fair PROTO value is about \(-0.175\).
The "Small-N" flag appears when \(N<100\); below that the normal approximation is only rough.</p>
)---",

proto_mc_trials = r"---(
<p>Run \(T\) independent fair PROTO histories of the same length \(N\), compute the cumulative \(Z^{(t)}_n\) for each, and average them:
\(\overline Z^{\rm MC}_n=\frac1T\sum_t Z^{(t)}_n\).</p>
<p>The observed path is compared with that mean through
$$\Delta_n=Z^{\rm obs}_n-\overline Z^{\rm MC}_n,\quad D_{L2}=\frac1N\sum_{n=1}^N\Delta_n^2,\quad D_{\sup}=\max_n|\Delta_n|.$$
Each simulated history gets the same two scores (measured against the mean of the other \(T-1\) histories) and the p-value is the share of histories scoring at least as high as the data.</p>
<p><b>Points to know.</b> Since \(E[Z_n]=0\), \(\overline Z^{\rm MC}_n\) hovers near 0, so \(D_{L2}\) is essentially the average squared \(Z(n)\): an "energy" measure of how far the whole path wanders.
Resolution is \(1/(T+1)\). Memory is \(T\times N\) doubles (10,000 trials &times; 5,000 draws &asymp; 400 MB), so lower \(T\) for long histories.</p>
)---",

path_mc = r"---(
<p>The statistic is \(M=\max_{1\le n\le N}|Z(n)|\). Its null law has no simple closed form because the path is a correlated random walk, so it is simulated:
generate \(B\) fair PROTO histories, record \(M_b\), and take \(p=(1+\#\{M_b\ge M_{\rm obs}\})/(B+1)\).</p>
<p>The "95% bound" is the 0.95 quantile of \(M_b\). A path that stays inside \(\pm\) that bound at every \(n\) is consistent with fairness; this is a <b>simultaneous</b> band.
The shaded ribbon in the plot is the narrower <i>pointwise</i> band (mean &plusmn; 1.96 SD at each \(n\)); leaving it at some \(n\) is common under fairness, whereas exceeding the simultaneous bound is not.</p>
)---",

max = r"---(
<p>The largest adjacent gap \(G_{\max}=\max_i G_i\) measures clustering: a small value means numbers are spread evenly, a large value means they bunch into one part of the range.
It ranges from \(\lceil (n-1)/(m-1)\rceil\) to \(n-m+1\).</p>
<p><b>Exact law.</b> The number of \(m\)-subsets with every gap \(\le k\) is \(\sum_s c_k(s)\,(n-s)\), where \(c_k(s)\) counts the ways to write \(s\) as an ordered sum of \(m-1\) gaps in \([1,k]\)
(found by dynamic programming) and \(n-s\) is the number of starting positions. Dividing by \(\binom nm\) gives \(P(G_{\max}\le k)\), and differences give the pmf.
The engine uses this exact law (no simulation noise) for the \(\chi^2\) comparison and for the mean-of-maxima test, whose null mean and SD come from the same pmf.</p>
<p>For PROTO the sorted digits' maximum gap law is computed exactly by enumerating all 11,440 digit multisets with multinomial weights; the last bar groups gaps &ge;8.</p>
)---",

rolling = r"---(
<p>Slide a window of \(w\) consecutive draws across the history and compute a rate in each window (for pool games, the share of draws containing a consecutive pair; for PROTO, a standardised sum).
Under fairness each window rate has mean \(p_0\) and standard deviation \(\sqrt{p_0(1-p_0)/w}\).</p>
<p>The test statistic is the <b>largest</b> window deviation \(\max_i|\hat p_i-p_0|\). Because there are about \(N-w+1\) overlapping windows, a single window outside \(p_0\pm1.96\,\mathrm{SD}\) is expected by chance;
the Monte Carlo p-value accounts for this "scan" effect by applying the same maximum to simulated fair histories.</p>
<p><b>Row order is essential</b>: stack files oldest to newest, otherwise windows mix different periods and the scan is meaningless. Choose \(w\) large enough that \(w\,p_0(1-p_0)\gtrsim 10\).</p>
)---",

uniform = r"---(
<p>Each number should appear equally often. With \(N\) draws of \(m\) numbers from a pool of \(n\), the expected count is \(E=Nm/n\) and
$$\chi^2=\sum_{i=1}^n\frac{(O_i-E)^2}{E}.$$</p>
<p><b>Why not the textbook \(\chi^2_{n-1}\)?</b> Within one draw the numbers are drawn without replacement, so each count is a sum of Bernoulli(\(m/n\)) variables with
\(\mathrm{Var}(O_i)=N\frac mn(1-\frac mn)\). Then \(E[\chi^2]\approx n-m\) (for LOTTO about 43, not 48), so the classical reference law is not exact. The Monte Carlo p-value simulates the same
statistic and avoids this issue.</p>
<p>The dashed line is \(E\). Individual bars far from it are less informative than the overall \(\chi^2\): with \(n\) bars, a few lying beyond \(\pm2\) SD is normal.</p>
)---",

bonus = r"---(
<p><b>One bonus ball</b> (TZOKER joker 1/20, LOTTO extra): tested like the main numbers. Expected count \(E=N/n_b\) per value, Pearson \(\chi^2\) and a Monte Carlo p-value.</p>
<p>The LOTTO extra number is drawn from the numbers not already chosen, but by symmetry its marginal law is still uniform on \(\{1,\dots,49\}\), so the same test applies. Rows where the extra duplicates a main number are rejected as invalid data.</p>
<p><b>Two or more bonus balls</b> (Eurojackpot stars 2/12): the balls are drawn without replacement, so no uniformity test is used. The Drakakis minimum-gap test is applied instead. Sort the \(b_m\) bonus balls from a pool of \(n_b\) and let \(D\) be the smallest adjacent gap:
$$P(D\ge k)=\frac{\binom{n_b-(k-1)(b_m-1)}{b_m}}{\binom{n_b}{b_m}},\qquad P(D=k)=P(D\ge k)-P(D\ge k+1).$$
For the two Eurojackpot stars this gives \(P(D=1)=11/66\approx0.167\). The p-value compares the observed minimum-gap distribution with the fair model by Monte Carlo. A rolling-window scan of the consecutive-pair rate is reported as well (oldest row first).</p>
)---",

euro_gap = r"---(
<p>With two stars \(B_1\ne B_2\) from \(\{1,\dots,n_b\}\), \(D=|B_2-B_1|\) is the minimum gap, and \(P(D\ge k)=\binom{n_b-k+1}{2}\big/\binom{n_b}{2}\), which is the Drakakis law for \(m=2\). Hence
$$P(D=g)=\frac{n_b-g}{\binom{n_b}{2}},\quad g=1,\dots,n_b-1,\qquad E[D]=\frac{n_b+1}{3}.$$
For \(n_b=12\): \(P(D=1)=0.167\) and \(E[D]=4.33\).</p>
<p>The reported p-value is the Drakakis minimum-gap Monte Carlo test, the same test as on the Bonus tab. It is not a uniformity test.</p>
)---",

positions = r"---(
<p>PROTO digits are ordered, so each of the seven positions should itself be uniform on 0&ndash;9. The heat map shows, for every position and digit, the standardised Pearson residual
$$r=\frac{O-E}{\sqrt{E(1-0.1)}},\qquad E=N/10.$$
Under fairness \(r\) is roughly standard normal; with 70 cells a few \(|r|>2\) are expected and values beyond about 3.5 deserve a closer look.</p>
<p>The table gives a per-position \(\chi^2\) (9 degrees of freedom, mean 9). Adjacent-digit correlations \(\rho(D_j,D_{j+1})\) should be 0 with standard error about \(1/\sqrt N\);
a value beyond \(\pm2/\sqrt N\) suggests neighbouring digits are not independent.</p>
)---",

patterns = r"---(
<p><b>Distinct digits.</b> The number \(K\) of different digits among the seven follows
$$P(K=k)=\frac{S(7,k)\,10!/(10-k)!}{10^7},\quad S(7,k)=1,63,301,350,140,21,1,$$
(Stirling numbers of the second kind). For example \(P(K=7)=604{,}800/10^7\approx6.05\%\) and \(P(K=1)=10^{-6}\).</p>
<p><b>Sequential steps.</b> For adjacent digits, \(|D_{j+1}-D_j|=0\) has probability 0.10 and \(=k\) (\(1\le k\le9\)) has probability \(2(10-k)/100\), i.e. 0.18, 0.16, &hellip;, 0.02.
Adjacent differences within a draw share digits, so their counts are not independent and the nominal \(\chi^2\) law does not apply; the Monte Carlo p-value simulates whole draws and handles this.</p>
<p><b>Even / high counts.</b> The number of even digits (0,2,4,6,8) and of "high" digits (5&ndash;9) in a draw are each Binomial(7, 0.5).</p>
)---"
)

THEORY <- Map(function(nm, html) mk_theory("Theory: how this tab works", html), names(THEORY_HTML), THEORY_HTML)
names(THEORY) <- names(THEORY_HTML)

THEORY_REFERENCES <- tags$div(class = "math-block", HTML(r"---(
<h5>Core formulas</h5>
$$P(D\ge k)=\frac{\binom{n-(k-1)(m-1)}{m}}{\binom{n}{m}}\qquad
\mu_S=\frac{m(n+1)}2,\ \ \sigma_S^2=m\frac{n^2-1}{12}\frac{n-m}{n-1}$$
<h5>References</h5>
<ul>
<li>Drakakis, K. (2005). <i>Distances between the winning numbers in Lottery.</i> arXiv:math/0507469.</li>
<li>Phipson, B. &amp; Smyth, G. K. (2010). Permutation P-values should never be zero. <i>Stat. Appl. Genet. Mol. Biol.</i> 9(1). doi:10.2202/1544-6115.1585.</li>
<li>Benjamini, Y. &amp; Hochberg, Y. (1995). Controlling the false discovery rate. <i>J. R. Stat. Soc. B</i> 57, 289&ndash;300.</li>
<li>Pearson, K. (1900). On the criterion that a given system of deviations... <i>Philosophical Magazine</i> 50, 157&ndash;175.</li>
<li>Student (Gosset, W. S.) (1908). The probable error of a mean. <i>Biometrika</i> 6, 1&ndash;25.</li>
<li>Efron, B. (1979). Bootstrap methods: another look at the jackknife. <i>Ann. Statist.</i> 7, 1&ndash;26.</li>
</ul>
<p class="text-muted">All diagnostics test compatibility with a fair-draw model; they do not prove fraud or certify fairness.</p>
)---"))

TAB_SUMMARY <- c(
  overview = "All tests with raw and BH-adjusted p-values.",
  data = "Preview of the stacked data before validation.",
  gaps = "Minimum adjacent gap against its exact law.",
  proto_clt = "PROTO digit sum against the exact 7-fold convolution.",
  clt_all = "Cumulative Z(n) of draw sums using FPC-corrected moments.",
  clt_corrected = "Student-t and bootstrap checks of the mean sum.",
  proto_mc_trials = "Observed Z(n) path against averaged simulated paths.",
  path_mc = "Whole-path supremum test with simultaneous bound.",
  max = "Largest adjacent gap against its simulated law.",
  rolling = "Scan statistic over sliding windows (needs ordered rows).",
  uniform = "Chi-square uniformity of main numbers or digits.",
  bonus = "Chi-square uniformity of bonus numbers.",
  euro_gap = "Exact law of |B2 - B1| for two bonus numbers.",
  positions = "PROTO per-position digit uniformity and adjacent correlation.",
  patterns = "PROTO distinct-digit and step-size patterns.",
  guide = "Symbols and methodology for each game.",
  quality = "Import, validity and duplicate checks.",
  theory = "Core formulas and references.")

GAME_GUIDE_UI <- function() tags$div(
  tags$table(class = "table table-sm",
    tags$thead(tags$tr(lapply(c("Game", "Main (n, m)", "Bonus (b_n, b_m)", "E[S]", "Var(S)", "Main tests"), tags$th))),
    tags$tbody(
      tags$tr(tags$td("TZOKER"), tags$td("45, 5"), tags$td("20, 1"), tags$td("115"), tags$td("766.7"), tags$td("gaps, CLT, uniformity, bonus uniformity")),
      tags$tr(tags$td("Eurojackpot"), tags$td("50, 5"), tags$td("12, 2"), tags$td("127.5"), tags$td("956.25"), tags$td("+ star-gap law")),
      tags$tr(tags$td("LOTTO"), tags$td("49, 6"), tags$td("49, 1 (extra)"), tags$td("150"), tags$td("1,075"), tags$td("gaps, CLT, uniformity, extra uniformity")),
      tags$tr(tags$td("PROTO"), tags$td("digits 0-9, 7"), tags$td("none"), tags$td("31.5"), tags$td("57.75"), tags$td("exact PMF, path, positions, patterns"))
    )),
  tags$p(HTML(r"---(<b>Symbols.</b> \(n\): pool size; \(m\): numbers drawn; \(S\): sum of drawn numbers; \(D\): minimum adjacent gap; \(N\): number of draws; \(B\): simulation repetitions; \(Z(n)\): cumulative standardised mean after \(n\) draws.)---"))
)
