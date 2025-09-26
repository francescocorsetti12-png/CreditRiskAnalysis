#CREDIT RISK
library(xts)
library(qrmdata)
library(qrmtools)
library(rugarch)
library(PerformanceAnalytics)
library(quantmod)
library(sde)      # simulazione di processi stocastici continui
library(Matrix)   # operazioni avanzate su matrici (esponenziali, sparse)

############################################################
## 1. Simulazione di un moto Browniano (Brownian Motion)
############################################################

# Il moto Browniano è un processo stocastico fondamentale in finanza,
# usato per modellare l'evoluzione di variabili continue nel tempo, come prezzi azionari,
# tassi d'interesse o rumore di mercato.

T <- 2        # orizzonte temporale (in anni)
N <- 250      # numero di intervalli (giorni lavorativi all'anno)
t <- 1:(N*T)  # vettore dei tempi discreti di simulazione
npath <- 400  # numero di traiettorie simulate

set.seed(271) # assicura riproducibilità dei risultati

# Simuliamo incrementi normali indipendenti standardizzati per passo temporale
# Il moto browniano W_t ha incrementi normali con varianza proporzionale al passo dt.
# Cumsum serve a costruire il percorso cumulativo di W_t.
W.t.paths <- replicate(npath, cumsum(rnorm(N*T)/sqrt(N)))

# Stampiamo alcune righe per verificare l'output
head(W.t.paths[, c(1,3,5)])

############################################################
## 2. Visualizzazione delle traiettorie e verifica della densità
############################################################

# Visualizziamo le traiettorie simulate per capire il comportamento del processo
layout(cbind(1, 2), width = c(1, 1/2)) # imposta layout grafico

yran <- range(W.t.paths) # estremo range verticale per il plot

opar <- par(mar = c(4.5, 4.2, 1, 0.5)) # margini del plot

plot(t, W.t.paths[,1], type = "l", ylim = yran,
     xlab = "Time t (in business days)",
     ylab = expression("Brownian motion paths"~W[t]))

for(k in 2:npath){
  # Le linee sono disegnate con trasparenza per evitare sovrapposizione eccessiva
  lines(t, W.t.paths[,k], col = adjustcolor("black", alpha.f = 1/(1+npath/14)))
}

# Densità empirica del valore finale W_T stimata tramite kernel density
dens <- density(W.t.paths[nrow(W.t.paths),])

# Densità teorica: normale con media 0 e varianza T (proprietà base del moto browniano)
dN <- dnorm(dens$x, mean = 0, sd = sqrt(T))

par(mar = c(4.5, 0.5, 1, 3)) # margini per il secondo plot

plot(dens$y, dens$x, type = "l", xlab = expression("Density of"~W[T]),
     xlim = range(c(dens$y, dN)), ylab = "", yaxt = "n", ylim = yran)

lines(dN, dens$x, lty = 2) # sovrappone la densità teorica a quella stimata

axis(4) # asse y secondario

legend("topright", bty = "n", lty = 1:2, cex = 0.7,
       legend = c("Density estimate", "True normal density"))

par(opar)
layout(1)

############################################################
## Interpretazione dell'output grafico
############################################################

# Grafico a sinistra: Traiettorie del moto browniano (W_t)
# - Ogni linea rappresenta un percorso simulato del moto browniano su un orizzonte di 2 anni (circa 500 giorni lavorativi).
# - Le traiettorie oscillano intorno a zero senza trend definito, mostrando la natura casuale del processo.
# - L'ampiezza dell'oscillazione cresce con il tempo, coerente con la varianza che aumenta linearmente con T.
# - La linea più scura evidenzia la prima traiettoria simulata, per permettere una migliore visualizzazione.

# Grafico a destra: Densità stimata vs Densità teorica del valore finale W_T
# - La linea continua è la densità stimata dai dati simulati tramite kernel density.
# - La linea tratteggiata rappresenta la densità teorica normale con media 0 e varianza T,
#   proprietà fondamentale del moto browniano standard.
# - L'ottima sovrapposizione tra le due curve conferma la correttezza della simulazione e della stima.
# - Piccole differenze sono dovute a rumore statistico e approssimazione nella stima non parametrica.

# Conclusione:
# - Le simulazioni replicano fedelmente il comportamento atteso del moto browniano.
# - La distribuzione finale è approssimativamente normale, con varianza proporzionale al tempo.
# - Questo conferma il corretto funzionamento del codice e la validità del modello simulato.
##----------------------------------------------------------------------------------------------------

############################################################
## 3. Moto Browniano ponte (Brownian Bridge)
############################################################

# Un Brownian Bridge è un moto browniano vincolato a tornare a zero al tempo T.
# Serve a modellare processi condizionati a un valore finale noto (utile per opzioni path-dependent).

B.t.paths <- apply(W.t.paths, 2, function(W.t) W.t - ((1:length(W.t))/length(W.t)) * tail(W.t, n=1))

yran <- range(B.t.paths)

plot(t, B.t.paths[,1], type = "l", ylim = yran,
     xlab = "Time t (in business days)", ylab = expression("Brownian bridge paths"~B[t]))

for(k in 2:npath)
  lines(t, B.t.paths[,k], col = adjustcolor("black", alpha.f = 1/(1+npath/14)))

############################################################
## Interpretazione dell'output grafico: Brownian Bridge
############################################################

# Il grafico mostra molte traiettorie simulate di un Brownian Bridge B_t
# - A differenza del moto browniano standard, il Brownian Bridge è vincolato a tornare a zero al tempo finale T.
# - Questo significa che tutte le traiettorie partono da 0 e tornano a 0, mentre nel mezzo possono oscillare liberamente.
# - L'effetto visibile è una “concentrazione” delle traiettorie intorno allo zero in corrispondenza dell'inizio e della fine,
#   con maggiore variabilità nella parte centrale del tempo.
# - La linea più scura rappresenta la prima traiettoria simulata, per evidenziare un singolo esempio.
# - L'andamento del Brownian Bridge è utile per modellare processi condizionati,
#   ad esempio il valore di opzioni path-dependent dove il valore finale è noto o fissato.

# Conclusione:
# - Il grafico conferma che la trasformazione applicata a W_t produce traiettorie che rispettano il vincolo finale.
# - Le simulazioni sono coerenti con la teoria matematica del Brownian Bridge.
#---------------------------------------------------------------------------------------------------------------------------------

############################################################
## 4. Simulazione di un moto browniano geometrico (GBM)
############################################################

# Il GBM è modello classico per l'evoluzione dei prezzi azionari nel modello Black-Scholes,
# definito come: S_t = S_0 * exp( (r - sigma^2/2)*t + sigma * W_t )

S <- 10    # prezzo iniziale
r <- 0.01  # tasso risk-free annuo
sig <- 0.2 # volatilità annua

set.seed(271)

S.paths <- replicate(npath, S * exp(cumsum(rnorm(N*T, mean = (r - sig^2/2)/N, sd = sqrt(sig^2/N)))))

############################################################
## 5. Visualizzazione GBM e confronto densità
############################################################

layout(cbind(1, 2), width = c(1, 1/2))

yran <- range(S.paths)
opar <- par(mar = c(4.5, 4.2, 1, 0.5))

plot(t, S.paths[,1], type = "l", ylim = yran,
     xlab = "Time t (in business days)", ylab = expression("Geometric Brownian motion paths"~S[t]))

for(k in 2:npath)
  lines(t, S.paths[,k], col = adjustcolor("black", alpha.f = 1/(1+npath/14)))

dens <- density(S.paths[nrow(S.paths),])

# La densità teorica è lognormale, derivata dalla distribuzione di S_t nel modello GBM
dLN <- dlnorm(dens$x, meanlog = log(S) + ((r - sig^2/2)/N)*(N*T), sdlog = sqrt((sig^2/N)*(N*T)))

par(mar = c(4.5, 0.5, 1, 3))

plot(dens$y, dens$x, type = "l", xlab = expression("Density of"~S[T]),
     xlim = range(c(dens$y, dLN)), ylab = "", yaxt = "n", ylim = yran)

lines(dLN, dens$x, lty = 2)

axis(4)

legend("topright", bty = "n", lty = 1:2, cex = 0.7,
       legend = c("Density estimate", "True LN density"))

par(opar)
layout(1)

############################################################
## Interpretazione dell'output grafico: Geometric Brownian Motion (GBM)
############################################################

# Grafico a sinistra: Traiettorie simulate del prezzo azionario S_t secondo GBM
# - Ogni linea rappresenta un percorso simulato del prezzo, partendo da S_0 = 10.
# - Il GBM incorpora un trend drift dato da (r - sigma^2/2) e una componente casuale proporzionale a sigma.
# - Le traiettorie mostrano un andamento crescente e variabilità crescente nel tempo,
#   tipico di processi che modellano prezzi azionari positivi.
# - La linea più scura evidenzia la prima traiettoria simulata per maggior chiarezza visiva.

# Grafico a destra: Densità stimata vs densità teorica lognormale del valore finale S_T
# - La linea continua è la densità stimata con kernel density basata sulle simulazioni.
# - La linea tratteggiata è la densità teorica lognormale, derivata dalla distribuzione esatta del GBM.
# - L'ottima sovrapposizione conferma che la simulazione riproduce fedelmente il comportamento teorico.
# - Questo rafforza la validità del modello GBM per descrivere l'evoluzione del prezzo in questo contesto.

# Conclusione:
# - Le simulazioni seguono la teoria: prezzi sempre positivi, con distribuzione lognormale a scadenza.
# - La varianza e la media del processo crescono nel tempo secondo i parametri r e sigma scelti.
# - Il codice è corretto e consente di analizzare scenari realistici per pricing e risk management.
#------------------------------------------------------------------------------------------------------------------------


############################################################
## 6. Modello CIR per tassi di interesse (Cox-Ingersoll-Ross)
############################################################

# CIR modella l'evoluzione del tasso di interesse corto, mantenendo la positività del tasso.
# La dinamica è: dr_t = k(theta - r_t) dt + sigma sqrt(r_t) dW_t

theta <- 0.1  # livello di lungo termine del tasso
k <- 0.02     # velocità di ritorno alla media (mean reversion speed)
sigma <- 0.04 # volatilità

# La condizione 2k*theta > sigma^2 garantisce positività del processo CIR
stopifnot(2*k*theta - sigma^2 > 0)

# Modello sotto misura reale Q con premio per il rischio lambda
lambda <- 0.5
k.bar <- k + lambda*sigma
theta.bar <- k*theta / (k + lambda*sigma)
stopifnot(2*k.bar*theta.bar - sigma^2 > 0)

# Funzioni affini A(t,T) e B(t,T) per prezzo bond zero-coupon nel modello CIR
Afunc <- function(t,T){
  h <- sqrt(k^2 + 2*sigma^2)
  numerator <- 2*h*exp((k + h)*(T - t)/2)
  denominator <- 2*h + (k + h)*(exp(h*(T - t)) - 1)
  (numerator/denominator)^(2*k*theta / sigma^2)
}

Bfunc <- function(t,T){
  h <- sqrt(k^2 + 2*sigma^2)
  numerator <- 2*(exp(h*(T - t)) - 1)
  denominator <- 2*h + (k + h)*(exp(h*(T - t)) - 1)
  numerator/denominator
}

# Calcolo prezzo zero coupon bond dato il tasso corto rt
price <- function(t,T,rt){
  Afunc(t,T)*exp(-Bfunc(t,T)*rt)
}

# Calcolo rendimento (yield to maturity) del bond
yield <- function(t,T,rt,k){
  -log(price(t,T,rt))/(T - t)
}

r0 <- 0.005 # tasso corto iniziale

# Definiamo drift e volatilità per simulazione CIR (misura reale)
dfunc <- parse(text = paste(k.bar, "* (", theta.bar, " - x)", sep = ""))
sfunc <- parse(text = paste(sigma, "* sqrt(x)", sep = ""))

n.paths <- 20
Thorizon <- 0.5
n.days <- floor(Thorizon * 365)

set.seed(13)

# Simuliamo i percorsi del tasso corto con la funzione sde.sim
paths <- sde.sim(t0 = 0, T = Thorizon, N = n.days, X0 = r0, drift = dfunc, sigma = sfunc, M = n.paths)

times <- (0:n.days)/365

# Visualizziamo i percorsi simulati di r_t
op <- par(mar = c(3, 3, 2, 1), mgp = c(2,1,0))
plot(times, paths[,1], type = "l", xlab = "t", ylab = expression(r[t]), ylim = range(paths))
for(i in 2:n.paths)
  lines(times, paths[,i], col = i)
par(op)

############################################################
## Interpretazione del grafico e spiegazione del modello CIR
############################################################

# Il grafico mostra 20 possibili traiettorie simulate del tasso di interesse corto r_t 
#(È il tasso di interesse istantaneo o a brevissimo termine che governa il costo del denaro per un periodo infinitesimale di tempo)
# utilizzando il modello CIR (Cox-Ingersoll-Ross) su un orizzonte di 0.5 anni (~182 giorni).

# Il modello CIR è molto usato in finanza per modellare tassi di interesse perché garantisce che r_t
# sia sempre positivo (a differenza del moto browniano standard).
# La dinamica è definita da:
# dr_t = k*(theta - r_t)*dt + sigma*sqrt(r_t)*dW_t
# dove:
# - theta è il livello di lungo termine del tasso (mean reversion level),
# - k è la velocità di ritorno alla media (mean reversion speed),
# - sigma è la volatilità, modulata dalla radice quadrata di r_t,
# - dW_t è il moto browniano standard incrementale.

# Condizione fondamentale per positività:
# 2*k*theta > sigma^2 (qui verificata con stopifnot).

# Misura reale Q tiene conto di premio per il rischio lambda:
# - k.bar e theta.bar sono i parametri corretti per la misura reale.

# Funzioni affini Afunc e Bfunc calcolano i coefficienti del prezzo di un bond zero-coupon:
# P(t,T) = A(t,T)*exp(-B(t,T)*r_t)
# Queste funzioni permettono di calcolare il prezzo e il rendimento (yield) del bond dato r_t.

# price() calcola il prezzo del bond zero-coupon dato il tasso corto corrente r_t.
# yield() calcola il rendimento a scadenza implicito dal prezzo.

# Simulazione:
# - Si parte da un valore iniziale r0 = 0.005 (0.5%),
# - Si simulano 20 traiettorie indipendenti,
# - su un orizzonte di 0.5 anni (circa 182 giorni),
# - con passo temporale quotidiano.

# Il plot mostra la dinamica simulata di r_t, evidenziando come i tassi
# oscillino e tornino verso il livello medio theta.bar nel tempo.

# Le varie linee colorate rappresentano differenti possibili evoluzioni del tasso,
# riflettendo la natura stocastica e mean-reverting del modello CIR.

# In pratica, questo modello è utilizzato per:
# - Valutazione di strumenti a reddito fisso (bond, swaps),
# - Calcolo del valore attuale di flussi futuri soggetti a tassi variabili,
# - Analisi del rischio di tasso di interesse e pricing di derivati su tassi.
#-----------------------------------------------------------------------------------------------------------



############################################################
## 7. Valutazione di un Interest Rate Swap (IRS)
############################################################

# Un IRS è uno strumento derivato in cui due controparti si scambiano flussi di interesse: uno fisso e uno variabile.

tau <- 0.25        # intervallo di pagamento trimestrale
N <- 1000          # nozionale swap
Talpha <- 1        # inizio swap (forward start)
Tbeta <- 4         # fine swap
Tk <- seq(Talpha + tau, Tbeta, by = tau) # tempi di pagamento

# Funzione valore dello swap per il payer IRS (pagatore fixed)
PFS <- function(K, Talpha, Tbeta, Tk, N, tau, t, rt){
  # Valore corrente: differenza tra valore della posizione floating e quella fixed
  N * (price(t, Talpha, rt) - price(t, Tbeta, rt)) - N * tau * K * sum(price(t, Tk, rt))
}

# Calcoliamo il tasso fisso K che rende swap di valore iniziale nullo (fair rate)
tmp <- uniroot(PFS, c(0.0001, 0.1), Talpha = Talpha, Tbeta = Tbeta, Tk = Tk, N = N, tau = tau, t = 0, rt = r0)
K <- tmp$root

# Verifichiamo valore iniziale swap (dovrebbe essere ~0)
PFS(K, Talpha, Tbeta, Tk, N, tau, 0, r0)

# Calcolo valore swap per ogni tempo e ogni percorso simulato di tasso corto
swap.value <- matrix(NA, nrow = length(times), ncol = n.paths)
for(j in 1:n.paths){
  rt <- paths[,j]
  for(i in 1:length(times)){
    swap.value[i,j] <- PFS(K, Talpha, Tbeta, Tk, N, tau, times[i], rt[i])
  }
}

# Visualizzazione valori swap
op <- par(mar = c(3,3,2,1), mgp = c(2,1,0))
plot(times, swap.value[,1], type = "l", xlab = "t", ylab = expression(V[t]), ylim = range(swap.value))
for(i in 2:n.paths)
  lines(times, swap.value[,i], col = i)
par(op)

############################################################
## Interpretazione del grafico e spiegazione del pricing IRS
############################################################

# Il grafico mostra l'evoluzione del valore dello swap di tasso di interesse (IRS) nel tempo,
# simulato su diversi percorsi di tasso corto r_t (modello CIR).

# Un IRS è un derivato finanziario in cui due controparti si scambiano flussi di interesse:
# - Una paga un tasso fisso (fixed leg),
# - L'altra paga un tasso variabile (floating leg), tipicamente legato al tasso corto.

# Parametri principali:
# - tau = 0.25 rappresenta la frequenza di pagamento trimestrale.
# - N = 1000 è il nozionale, ovvero l'importo su cui si calcolano i pagamenti.
# - Talpha = 1 indica l'inizio effettivo dello swap (forward start).
# - Tbeta = 4 indica la scadenza finale dello swap.
# - Tk sono i tempi di pagamento trimestrali compresi tra Talpha+tau e Tbeta.

# La funzione PFS calcola il valore dello swap per il payer fixed (chi paga fisso, riceve variabile):
# - Il valore è dato dalla differenza tra il valore attuale dei flussi variabili e quello dei flussi fissi,
#   attualizzati tramite i prezzi dei bond zero-coupon calcolati con il modello CIR.

# Calcolo del tasso fisso K che rende lo swap di valore zero all'inizio (fair rate),
# usando la funzione uniroot per trovare la radice della funzione PFS.

# Successivamente si calcola il valore dello swap nel tempo e lungo i vari percorsi simulati del tasso corto,
# per osservare come il valore dell'IRS si evolve sotto scenari stocastici diversi.

# Il plot visualizza queste traiettorie, mostrando la variabilità e la dinamica del valore dello swap nel tempo.

# Applicazioni pratiche:
# - Valutazione di strumenti derivati su tassi,
# - Analisi del rischio di tasso d’interesse,
# - Supporto nelle decisioni di copertura e gestione del rischio finanziario.


############################################################
## 8. Analisi scenari tassi in salita e discesa
############################################################

prices0 <- price(0, Tk, r0)
yields0 <- yield(0, Tk, r0)

op <- par(mfrow = c(4,1), mar = c(3,3,2,1), mgp = c(2,1,0))

# Scenario tassi in aumento (scegliamo percorso j=16)
j <- 16
plot(times, paths[,j], type = "l", xlab = "t", ylab = expression(r[t]))
plot(times, swap.value[,j], type = "l", xlab = "t", ylab = expression(V[t]))

prices1 <- price(Thorizon, Tk, paths[length(times), j])
plot(Tk, prices0, xlab = "T", ylab = expression(p(t,T)), type = "b", ylim = range(prices0, prices1))
lines(Tk, prices1, type = "b", col = 2)

yields1 <- yield(Thorizon, Tk, paths[length(times), j])
plot(Tk, yields0, xlab = "T", ylab = expression(y(t,T)), type = "b", ylim = range(yields0, yields1))
lines(Tk, yields1, type = "b", col = 2)

# Scenario tassi in discesa (scegliamo percorso j=7)
j <- 7
plot(times, paths[,j], type = "l", xlab = "t", ylab = expression(r[t]))
plot(times, swap.value[,j], type = "l", xlab = "t", ylab = expression(V[t]))

prices1 <- price(Thorizon, Tk, paths[length(times), j])
plot(Tk, prices0, xlab = "T", ylab = expression(p(t,T)), type = "b", ylim = range(prices0, prices1))
lines(Tk, prices1, type = "b", col = 2)

yields1 <- yield(Thorizon, Tk, paths[length(times), j])
plot(Tk, yields0, xlab = "T", ylab = expression(y(t,T)), type = "b", ylim = range(yields0, yields1))
lines(Tk, yields1, type = "b", col = 2)

par(op)

############################################################
## Interpretazione dei grafici: Analisi scenari di tassi in salita e discesa
############################################################

# La figura è composta da quattro grafici uno sopra l'altro, che mostrano l'evoluzione
# del tasso corto, del valore dello swap, dei prezzi e dei rendimenti dei bond zero-coupon.

# Primo scenario: tassi in aumento (percorso j = 16)
# 1) Primo grafico: mostra l'andamento del tasso corto r_t nel tempo.
#    Si osserva una tendenza generale al rialzo dei tassi.
# 2) Secondo grafico: mostra come il valore dello swap V_t cambia nel tempo
#    seguendo l'andamento dei tassi in aumento.
# 3) Terzo grafico: confronta i prezzi dei bond zero-coupon p(t,T) per diverse scadenze T,
#    al tempo iniziale (linea nera) e al tempo finale (linea rossa).
#    I prezzi diminuiscono nel tempo in seguito all'aumento dei tassi.
# 4) Quarto grafico: mostra i rendimenti (yield to maturity) corrispondenti ai prezzi dei bond,
#    sempre al tempo iniziale (linea nera) e al tempo finale (linea rossa).
#    I rendimenti aumentano, coerentemente con l'aumento dei tassi.

# Secondo scenario: tassi in discesa (percorso j = 7)
# I quattro grafici sono analoghi a quelli sopra, ma con tassi che diminuiscono nel tempo:
# - Il tasso corto r_t decresce.
# - Il valore dello swap V_t scende.
# - I prezzi dei bond aumentano nel tempo.
# - I rendimenti diminuiscono.

# Questi grafici aiutano a comprendere come scenari di tasso differenti
# influenzino il valore degli strumenti finanziari e la curva dei rendimenti.


############################################################
## 9. Modello di transizione rating (catena di Markov a tempo continuo)
############################################################

# In credit risk si usa un modello a catena di Markov per descrivere
# la probabilità di migrazione di rating creditizi (es. A1, A2, ..., Default)

# Lambda è la matrice generator (intensità) di transizione tra rating,
# con diagonali negative e righe che sommano a zero (caratteristica di generatori)

Lambda <- structure(c(-0.0817988760059293, 0.00663655274412117, 0.000600210280876451,
                      0.000345909769685178, 0.000293924513908001, 0, 0.000815871122518043,
                      0, 0.0749346346627744, -0.0930093347815805, 0.0202980204078218,
                      0.00200627666417403, 0.000881773541724003, 0.000762650285432701,
                      0, 0, 0.00514818100736618, 0.0815905602071368, -0.0869759261560967,
                      0.0417859001779695, 0.00440886770862002, 0.0022879508562981,
                      0.00407935561259022, 0, 0.00114404022385915, 0.00361106546371299,
                      0.0615488360753306, -0.110345216529572, 0.0534942615312562, 0.00343192628444715,
                      0.0057110978576263, 0, 0.000572020111929575, 0.000585578183304809,
                      0.00321930968833733, 0.0588046608464803, -0.176844582534647,
                      0.0531948574089309, 0.0138698090828067, 0, 0, 0.000487981819420674,
                      0.0012004205617529, 0.00615719390039617, 0.108360170794083, -0.190567240072496,
                      0.134618735215477, 0, 0, 9.75963638841349e-05, 0.000109129141977537,
                      0.000622637585433321, 0.00666228898191469, 0.102671794676377,
                      -0.828109189355814, 0, 0, 0, 0, 0.000622637585433321, 0.00274329546314134,
                      0.0282180605610099, 0.669014320464795, 0), dim = c(8, 8), dimnames = list(
                        c("A1", "A2", "A3", "B1", "B2", "B3", "C", "D"), c("A1",
                                                                           "A2", "A3", "B1", "B2", "B3", "C", "D")))



# Verifica che righe sommano a zero
apply(Lambda, 1, sum)

# La matrice di probabilità di transizione annuale è data dall'esponenziale della matrice generator:
P <- as.matrix(expm(Lambda))

############################################################
## Interpretazione e spiegazione modello di transizione rating
############################################################

# Nel contesto del credit risk, si usa una catena di Markov a tempo continuo
# per modellare la migrazione tra diversi rating creditizi (es. A1, A2, ..., Default).
# Questo permette di stimare le probabilità di transizione dei rating nel tempo.

# Lambda è la matrice generator (o matrice delle intensità di transizione),
# che descrive la velocità istantanea con cui si passa da uno stato (rating) ad un altro.
# Caratteristiche della matrice generator Lambda:
# - Le diagonali sono negative (perché rappresentano l'uscita dallo stato corrente),
# - La somma degli elementi di ogni riga è zero (entrate + uscite bilanciate),
#   requisito fondamentale per matrici generatori di catene di Markov a tempo continuo.

# Il codice 'apply(Lambda, 1, sum)' verifica proprio che ogni riga sommi a zero,
# confermando che Lambda è una matrice generator valida.

# La matrice P delle probabilità di transizione annuale si ottiene con la matrice esponenziale di Lambda:
# P = expm(Lambda)
# Dove expm() è la funzione matrix exponential.
# P contiene le probabilità di migrazione tra rating nell'arco di un anno.

# Ogni elemento P[i,j] rappresenta la probabilità di passare dal rating i al rating j in un anno.

# Questo modello consente di:
# - Simulare la dinamica dei rating nel tempo,
# - Calcolare la probabilità di default o di downgrade/upgrade,
# - Supportare la valutazione del rischio di credito di portafogli e singoli obbligati.


############################################################
## 10. Simulazione delle migrazioni rating nel tempo
############################################################

nr <- dim(Lambda)[1]             # numero di stati
migrates <- -diag(Lambda)[-nr]  # tasso di uscita da ogni stato (escluso Default)

nms <- names(migrates)           # nomi degli stati non-default

# probabilità condizionate di transizione da uno stato all'altro (fuori diagonale)
transprobs <- Lambda[-nr,] / migrates
apply(transprobs, 1, sum)        # devono sommare a 1

set.seed(17)
nfirms <- 5000                  # numero aziende nel portafoglio

# composizione iniziale del portafoglio in rating
fractions <- c(0.1, 0.15, 0.15, 0.2, 0.2, 0.1, 0.1)
initial.ratings <- sample(nms, size = nfirms, replace = TRUE, prob = fractions)
table(initial.ratings)

T <- 20   # orizzonte temporale simulazione (anni)

# Data frame vuoto per salvare gli eventi di rating
rowmax <- nfirms * 5 # max numero eventi stimato (circa)
output <- data.frame(id = numeric(rowmax), starttime = numeric(rowmax), endtime = numeric(rowmax),
                     startrating = rep("", rowmax), endrating = rep("", rowmax), stringsAsFactors = FALSE)

count <- 0

# Simulazione eventi di rating per ogni azienda
for(i in 1:nfirms){
  endtime <- 0
  endrating <- initial.ratings[i]
  while((endtime < T) & (endrating != "D")){
    count <- count + 1
    starttime <- endtime
    startrating <- endrating
    
    # tempo di permanenza in stato attuale: esponenziale con parametro migrates[startrating]
    endtime <- starttime + rexp(n=1, rate = migrates[startrating])
    
    # se siamo ancora entro l'orizzonte T, scegliamo il prossimo stato in base a transprobs
    if(endtime <= T){
      pvals <- transprobs[startrating, nms != startrating]
      endrating <- sample(names(pvals), size = 1, prob = pvals)
    }
    
    # se oltre T, si ferma a T
    if(endtime > T){
      endtime <- T
    }
    
    # salviamo evento
    output[count, ] <- list(i, starttime, endtime, startrating, endrating)
  }
}

# Rimuoviamo righe vuote
output <- output[1:count,]

# Convertiamo colonne rating in fattori
output$startrating <- as.factor(output$startrating)
output$endrating <- as.factor(output$endrating)
output$time <- output$endtime - output$starttime

RatingEvents <- output

head(RatingEvents)

############################################################
## Interpretazione e spiegazione simulazione migrazioni rating
############################################################

# nr: numero totale degli stati di rating considerati (incluso Default)
# migrates: tasso di uscita da ogni stato non-default (il tasso con cui il processo lascia lo stato corrente);
#           è calcolato come il valore assoluto della diagonale della matrice generator tranne per lo stato di Default.

# nms: nomi degli stati non di default (cioè i rating “attivi”)

# transprobs: matrice delle probabilità condizionate di transizione da uno stato all'altro,
#             calcolata dividendo le intensità di transizione (fuori diagonale) per il tasso totale di uscita;
#             ogni riga somma a 1, rappresentando una distribuzione di probabilità.

# Si fissa un seed per la riproducibilità delle simulazioni.

# nfirms: numero di aziende simulate nel portafoglio.

# fractions: distribuzione iniziale dei rating delle aziende (fractions[i] = probabilità di partire dallo stato i-esimo).

# initial.ratings: vettore con il rating iniziale assegnato ad ogni azienda, campionato secondo fractions.

# T: orizzonte temporale di simulazione (in anni).

# output: data frame preallocato per salvare gli eventi di migrazione dei rating,
#         ogni riga rappresenta un evento di cambio di rating per un’azienda.

# Ciclo principale di simulazione per ogni azienda:
# - Si parte dal rating iniziale.
# - Si simula il tempo di permanenza nello stato attuale come variabile esponenziale,
#   parametrizzata dal tasso di uscita dallo stato.
# - Se il tempo di permanenza non supera l'orizzonte T, si sceglie il rating successivo
#   in modo casuale secondo le probabilità di transizione condizionate.
# - Se si supera T, si ferma la simulazione per quell’azienda.
# - Ogni evento (cambio di rating con tempo di inizio e fine) viene salvato in output.

# Alla fine si rimuovono le righe non utilizzate e si convertono le colonne relative ai rating in fattori.

# Il data frame RatingEvents contiene ora la simulazione completa degli eventi di migrazione di rating
# per tutte le aziende nel portafoglio lungo l'orizzonte temporale T.

# head(RatingEvents) mostra le prime righe con esempi di eventi simulati (id azienda, rating iniziale, rating finale, tempi).



############################################################
## 11. Stima della matrice generatrice \hat{\Lambda}
############################################################

# Contiamo numero di transizioni da stato j a stato k
Njktable <- table(RatingEvents$startrating, RatingEvents$endrating)

# Sommiamo il tempo trascorso in ogni stato j (risk set)
RiskSet <- by(RatingEvents$time, RatingEvents$startrating, sum)

# Nomi degli stati
Jlevels <- levels(RatingEvents$startrating)
Klevels <- levels(RatingEvents$endrating)

# Matrice con tempo totale trascorso in ogni stato (colonne corrispondono a stati k)
Njmatrix <- matrix(nrow = length(Jlevels), ncol = length(Klevels), as.numeric(RiskSet), byrow = FALSE)

# Stima base della matrice generator: \hat{\lambda}_{jk} = N_{jk} / Y_j
Lambda.hat <- Njktable / Njmatrix

# Aggiungiamo riga default (stato assorbente)
D <- rep(0, dim(Lambda.hat)[2])
Lambda.hat <- rbind(Lambda.hat, D)

# Correggiamo la diagonale affinché ogni riga sommi a zero
diag(Lambda.hat) <- 0
rowsums <- apply(Lambda.hat, 1, sum)
diag(Lambda.hat) <- -rowsums

# Verifica: ogni riga deve sommare a zero
apply(Lambda.hat, 1, sum)

# Calcoliamo la matrice di transizione annuale stimata
P.hat <- as.matrix(expm(Lambda.hat))



############################################################
## Interpretazione e spiegazione stima matrice generatrice \hat{\Lambda}
############################################################

# Njktable: conta il numero di transizioni osservate da uno stato j a uno stato k
#           estratte dai dati simulati di RatingEvents.

# RiskSet: somma totale del tempo trascorso nello stato j da tutte le aziende,
#          cioè il "risk set" o esposizione al rischio in quello stato.

# Jlevels e Klevels: livelli o categorie degli stati di partenza e arrivo.

# Njmatrix: matrice in cui per ogni riga (stato j) c'è il totale del tempo trascorso in j (esposizione),
#           replicato per ogni colonna (stato k) per poter fare il rapporto.

# Stima base di Lambda.hat: si calcola come rapporto tra il numero di transizioni da j a k
#                          e il tempo totale trascorso nello stato j,
#                          cioè \hat{\lambda}_{jk} = N_{jk} / Y_j,
#                          con Y_j = esposizione temporale in j.
# Questa è la stima classica della matrice generatrice in una catena di Markov a tempo continuo.

# Aggiunta della riga per lo stato di default D, che è uno stato assorbente (nessuna uscita).

# Correzione della diagonale di Lambda.hat:
# - La diagonale deve essere tale che la somma della riga sia zero,
#   quindi viene posta come il negativo della somma delle altre entrate della riga.

# Verifica che ogni riga sommi a zero (condizione necessaria per matrice generatrice).

# Calcolo della matrice di transizione annuale stimata P.hat tramite l’esponenziale della matrice generator.

# Infine, confrontare P.hat con la matrice di transizione P originale
# permette di valutare la qualità della stima \hat{\Lambda}.

# Questa procedura è fondamentale per stimare dinamiche di migrazione
# direttamente da dati osservati o simulati, e per analizzare rischi di credito.

############################################################
## Confronto tra matrice di transizione originale P e stimata P.hat
############################################################

# Stampiamo le matrici per confronto numerico
print("Matrice di transizione originale P:")
print(round(P, 4))

print("Matrice di transizione stimata P.hat:")
print(round(P.hat, 4))

# Calcoliamo la differenza assoluta tra le matrici per valutare l'errore
diff_mat <- abs(P - P.hat)

print("Differenze assolute tra P e P.hat:")
print(round(diff_mat, 4))

# Visualizziamo graficamente la differenza tra matrici
library(corrplot)

# Heatmap della matrice originale P
corrplot(P, is.corr = FALSE, method = "color", title = "Matrice di Transizione Originale P", mar=c(0,0,1,0))

# Heatmap della matrice stimata P.hat
corrplot(P.hat, is.corr = FALSE, method = "color", title = "Matrice di Transizione Stimata P.hat", mar=c(0,0,1,0))

# Heatmap delle differenze
corrplot(diff_mat, is.corr = FALSE, method = "color", title = "Differenze Assolute tra P e P.hat", mar=c(0,0,1,0))

############################################################
## Interpretazione heatmap differenze assolute tra P e P.hat
############################################################

# Il grafico rappresenta la mappa di calore (heatmap) delle differenze assolute
# tra la matrice di transizione originale P e quella stimata P.hat.

# Ogni cella indica la differenza in valore assoluto tra la probabilità di transizione
# dal rating indicato nella riga a quello indicato nella colonna.

# La scala colore va da giallo chiaro (differenze molto piccole, stima molto accurata)
# a marrone scuro (differenze più grandi, discrepanze maggiori tra stima e matrice originale).

# Celle chiare indicano che per quella particolare migrazione la stima Lambda.hat è molto precisa.

# Celle scure indicano che la stima è meno precisa, cioè c'è una discrepanza più rilevante
# nella probabilità di transizione stimata rispetto a quella originale.

# Nel grafico si osserva che le maggiori discrepanze si concentrano in transizioni
# associate agli stati B1, B2 e A3, mentre per gli altri stati la stima è generalmente buona.

# Differenze intorno al 1% sono comuni e accettabili nei modelli di transizione rating,
# considerando la natura stocastica e la complessità del modello.

# Questo grafico è utile per individuare le aree del modello dove la stima può essere migliorata
# o dove è necessario un approfondimento specifico per affinare i parametri.


