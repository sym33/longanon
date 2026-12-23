from pathlib import Path
import csv,collections,math,os
os.environ.setdefault('MPLCONFIGDIR','/private/tmp/longanon-matplotlib')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
root=Path(__file__).resolve().parents[2];base=Path(__file__).parent;res=base/'results';paper=root/'paper/decision-study'
read=lambda name:list(csv.DictReader(open(res/name,newline='')))
num=lambda x:float(x) if x not in (None,'','NA') else float('nan')
def fmt(x,n=3):
 v=num(x);return f'{v:.{n}f}' if math.isfinite(v) else 'NA'
summary=read('numeric-summary.csv');dec=read('numeric-decisions.csv');checks=read('numeric-requirement-checks.csv');choices=read('numeric-development-choices.csv');switches=read('switching-evidence.csv');ed=read('event-decisions.csv');ech=read('event-requirement-checks.csv');ec=read('event-development-choices.csv');null_utility=read('event-no-release-utility.csv');attacks=read('numeric-attack-means.csv');ea=read('event-attack-means.csv');raw_risks=list(csv.DictReader(open(base/'numeric-risks.csv')))
cells=list(dict.fromkeys(r['cell'] for r in dec));configs=['original','projection','rowwise_k4','sdc_k2','sdc_k4','sdc_k8','sts_k2','sts_k4','sts_k8','flex_b20'];tasks=['mean_effect','heterogeneity','observation_process']
labels={'regular_T16_rho0':'Regular: 16 visits, rho 0','regular_T64_rho0':'Regular: 64 visits, rho 0','regular_T16_rho0.8':'Regular: 16 visits, rho .8','regular_T64_rho0.8':'Regular: 64 visits, rho .8','irregular_T64_rho0_exogenous':'Irregular: exogenous visits','irregular_T64_rho0_informative':'Irregular: informative visits'}
colors=ListedColormap(['#b6dcb7','#edb0aa','#dddddd']);codes={'met':0,'failed':1,'inconclusive':2}
fig,axes=plt.subplots(3,1,figsize=(11,10),layout='constrained')
for ax,task in zip(axes,tasks):
 matrix=[[codes[next(r['status'] for r in dec if r['cell']==cell and r['config']==config and r['task']==task)] for config in configs] for cell in cells]
 ax.imshow(matrix,cmap=colors,vmin=0,vmax=2,aspect='auto');ax.set_yticks(range(len(cells)),[labels.get(c,c) for c in cells],fontsize=8);ax.set_xticks(range(len(configs)),configs,rotation=30,ha='right',fontsize=8)
 ax.set_title(task.replace('_',' ').capitalize(),fontsize=10)
 for i,row in enumerate(matrix):
  for j,v in enumerate(row):ax.text(j,i,['M','F','?'][v],ha='center',va='center',fontsize=8)
fig.suptitle('Declared joint requirements on 100 new validation cohorts per cell\nM = met, F = failed, ? = inconclusive; original/projection are controls',fontsize=11)
fig.savefig(res/'numeric-decisions.pdf');fig.savefig(res/'numeric-decisions.png',dpi=160);plt.close(fig)
econfigs=['original','lda_k2','lda_k4','tlkc_relative_k2','tlkc_relative_k4','tlkc_sequence_k4','flex_linked'];know=['order','coarse','exact'];etasks=['untimed','timed15','timed30']
fig,axes=plt.subplots(3,1,figsize=(10,8),layout='constrained')
for ax,task in zip(axes,etasks):
 matrix=[[codes[next(r['status'] for r in ed if r['config']==config and r['knowledge']==k and r['task']==task)] for config in econfigs] for k in know]
 ax.imshow(matrix,cmap=colors,vmin=0,vmax=2,aspect='auto');ax.set_yticks(range(3),know,fontsize=8);ax.set_xticks(range(7),econfigs,rotation=25,ha='right',fontsize=8)
 ax.set_title({'untimed':'Untimed progression: absolute tolerance .15','timed15':'Timed progression: absolute tolerance .15','timed30':'Timed progression: absolute tolerance .30 (large allowed loss)'}[task],fontsize=10)
 for i,row in enumerate(matrix):
  for j,v in enumerate(row):ax.text(j,i,['M','F','?'][v],ha='center',va='center',fontsize=8)
fig.suptitle('Paired event-knowledge comparison: 100 new validation cohorts\nMembership/FPR and progression requirements; no first-transition inference claim',fontsize=11)
fig.savefig(res/'event-decisions.pdf');fig.savefig(res/'event-decisions.png',dpi=160);plt.close(fig)
# German report, including denominators and direct links to every decision layer.
replay=list(csv.DictReader(open(base/'failure-replay.csv')));logs={s:list(csv.DictReader(open(base/f'{s}-logs.csv'))) for s in ['numeric','event']}
lines=['# Wann reichen Standardverfahren für longitudinale Daten?','',
'756 neue Studienkohorten: sechs numerische Zellen mit je acht Entwicklungskohorten und 100 Validierungskohorten sowie acht plus 100 Ereigniskohorten. Drei zusätzliche technische Probekohorten zählen nicht zur Studie. Die alten 0.9.0-Daten sind unverändert.','',
'16/64 variiert die Besuchszahl über denselben Sechsjahreshorizont, nicht die Follow-up-Dauer. AR-Korrelation gilt pro Kandidatenbesuch. Exogene und informative Besuchsprozesse können auch in ihren marginalen Besuchszahlen differieren; dies ist kein isolierter kausaler Effekt der Informativität.','',
'## Numerische Analysezuverlässigkeit','',
f'Die 58 zuvor fehlgeschlagenen Analysen umfassen {len(replay)} einzelne Original-/Synthesefits; {sum(r["recovered"]=="TRUE" for r in replay)} lassen sich mit der gemeinsamen neuen Regel schätzen. Das ist eine retrospektive Diagnose. Die neuen Analysen versuchen beide Optimierer und prüfen den Kovarianzscore unabhängig. Randlösungen/nichtpositive Hesse-Matrizen zählen im Entscheidungskriterium nicht als reguläre Inferenz.','',
'## Deklarierte Anforderungen','',
'Die Schwellen sind illustrative Betriebsanforderungen, keine klinisch oder rechtlich bestätigten Grenzen: maximale Membership-TPR 0,20 bei tatsächlicher FPR höchstens 0,10; inkrementeller Hidden-Inference-RMSE-Gewinn höchstens 20%; mittlere Effektänderung höchstens 0,05; Coverage mindestens 0,85; Analyseausfall höchstens 0,05. Heterogenität erfordert zusätzlich Varianz-/Abhängigkeitsverlust höchstens 20%, Beobachtungsprozesse höchstens 10% Besuchszahländerung und 0,10 absolute Änderung frühen Endes. Ereignisprogression wird bei 0,15 und teilweise 0,30 absoluter Toleranz geprüft; 0,30 erlaubt einen großen Verlust.','',
'„Erfüllt“ erfordert passende Monte-Carlo-Grenzen; „verfehlt“ eine entgegenstehende Grenze; sonst „unentschieden“. Mittelwertintervalle sind approximativ, Wilson-Intervalle für binäre Endpunkte. Angriffsgrenzen werden innerhalb ihrer Familie korrigiert, nicht global über alle Zellen und Ziele. Kein Angriffsvergleich beweist allgemeine Anonymität.','',
'## Alle Konfigurationen','',
'![Numerische Entscheidungen](numeric-decisions.png)','',
'Kontrollen sind keine auswählbaren Schutzstrategien. Die Originalanalyse muss selbst ausreichend kalibriert sein, bevor ein Problem dem Schutzverfahren zugeschrieben wird.','',
'| Zelle | Konfiguration | mittlerer Effekt | Coverage / alle 100 Versuche | nichtreguläre/fehlende Analyse | mittlere Steigungsvarianz | unabhängiger Forecast-RMSE |','|---|---|---:|---:|---:|---:|---:|']
for r in summary:
 if r['phase']=='validation':lines.append('| '+' | '.join([r['cell'],r['config'],fmt(r['estimate']),fmt(r['coverage']),fmt(r['analysis_failure']),fmt(r['variance']),fmt(r['forecast'])])+' |')
lines+=['','## Auswahl allein aus Entwicklungsdaten','',
'| Zelle | Ziel | Strategie | ausgewählt | Ergebnis unabhängiger Validierung |','|---|---|---|---|---|']
for r in choices:lines.append('| '+' | '.join(r[k] for k in ['cell','task','family','config','status'])+' |')
lines+=['','## Was einen Umstieg tatsächlich begründet','',
'| Zelle | Ziel | Befund |','|---|---|---|']
for r in switches:lines.append('| '+' | '.join(r[k] for k in ['cell','task','finding'])+' |')
lines+=['','## Ereignisse: dasselbe Release, anderes Zeitwissen','',
'![Ereignisentscheidungen](event-decisions.png)','',
'| Wissen | Ziel | Familie | ausgewählt | Validierung |','|---|---|---|---|---|']
for r in ec:lines.append('| '+' | '.join(r[k] for k in ['knowledge','task','family','config','status'])+' |')
lines+=['','Die Erstübergangszeit im ursprünglichen Verlauf bleibt nach Suppression/Generalisierung nicht allgemein identifiziert. Die vorliegenden Progressionskriterien sind ein anderes ausdrücklich genanntes Analyseziel. Linked flexsynth bietet hier keinen unterstützten gepoolten Cox-Inferenznachweis. Positive Wissensmuster jenseits TLKC L=2 sind Belastungstests außerhalb dieser formalen Wissensgrenze.','',
'## Nutzen gegenüber keiner Ereignisausgabe','',
'Ein bloßes Bestehen einer großen Fehlertoleranz beweist keinen Informationsgewinn. Die folgende gepaarte Kontrolle vergleicht gegen die Aussage „keine Progression“ ohne ausgegebene Ereignisse. Positive Verbesserung bedeutet geringeren Fehler des freigegebenen Verlaufs. Die Kontrolle ändert weder die vorher festgelegten Anforderungen noch die Entwicklungswahl.','',
'| Konfiguration | Ziel | Fehler ohne Ereignisausgabe | Fehler der Freigabe | Verbesserung | untere MC-Grenze | obere MC-Grenze |','|---|---|---:|---:|---:|---:|---:|']
for r in null_utility:lines.append('| '+' | '.join([r['config'],r['task'],fmt(r['no_release_error']),fmt(r['release_error']),fmt(r['improvement']),fmt(r['lower']),fmt(r['upper'])])+' |')
lines+=['',
'## Fehlerbilanz und Reproduktion','']
for scope,l in logs.items():
 counts=collections.Counter(r['status'] for r in l);lines.append(f'{scope}: {dict(counts)}; Freigabeaufrufe {sum(r["module"]=="release" for r in l)}.')
lines+=['',
'Alle [numerischen Einzelanforderungen](numeric-requirement-checks.csv), [Ereignisanforderungen](event-requirement-checks.csv), [numerischen Kohorten](numeric-cohorts.csv), [Ereigniskohorten](event-cohorts.csv) und [Umstiegsbefunde](switching-evidence.csv) sind gespeichert. Private Herkunftsgruppen-Diagnosen stehen separat in `../numeric-linkage.csv`; sie sind keine Individualidentifikation.','',
'Die numerische Entscheidung gilt nur für die festgelegten Level-/Shape-Angriffe mit zwei/acht bekannten Beobachtungen. Der ältere 0.9.0-Vergleich enthält zusätzlich 16 bekannte Beobachtungen und lernende Angreifer. Ein Bestehen der engeren neuen Prüfung widerlegt diese breitere Evidenz nicht und darf nicht als verbesserte Schutzwirkung durch Weglassen stärkerer Angreifer interpretiert werden.',
'Die Studie grenzt konkrete Einsatzfälle im getesteten Modell ein. Sie etabliert keine universellen Grenzwerte, keine globale simultane Karte aller klinischen Anwendungen und keine allgemeine Methodenrangfolge.']
(res/'REPORT.md').write_text('\n'.join(lines)+'\n')
# All LaTeX outcome content is generated from the final completed result tables.
esc=lambda s:str(s).replace('_',r'\_')
short={'met':'M','failed':'F','inconclusive':'?','no_development_candidate':'--'}
tex=[r'\subsection{New validation decisions}',
 'The study completed 756 distinct new cohorts, including 700 validation cohorts. The original comparison is retained; these outcomes concern the new fixed operating requirements.',
 r'\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{../../validation/decision-study/results/numeric-decisions.pdf}\caption{Requirement intersection for each numerical configuration. M: met; F: failed; ?: inconclusive. Original and projection are controls. Requirements and uncertainty are specific to this fixed study.}\end{figure}',
 r'\begin{table}[htbp]\centering\small\begin{tabular}{llcccc}\toprule Cell & Goal & Row & Vector & Temporal & Synth.\\\midrule']
for i,cell in enumerate(cells,1):
 for task in tasks:
  c=[r for r in choices if r['cell']==cell and r['task']==task]
  by={r['family']:short[r['status']] for r in c}
  tex.append(' & '.join(['C'+str(i),esc(task.replace('_',' '))]+[by.get(k,'--') for k in ['rowwise','vector','temporal','synthesis']])+r'\\')
tex+=[r'\bottomrule\end{tabular}\caption{Development-selected strategy confirmation. M/F/? as above; -- means no development configuration satisfied the mean requirements. C1--C6 correspond to the numeric figure rows. These are not matched-risk dominance comparisons.}\end{table}',
 r'\begin{figure}[htbp]\centering\includegraphics[width=\linewidth]{../../validation/decision-study/results/event-decisions.pdf}\caption{Paired knowledge comparison. The timed 0.30 tolerance permits substantial scientific loss; it cannot be interpreted as high fidelity.}\end{figure}']
switchcounts=collections.Counter(r['finding'] for r in switches)
tex.append('Switching interpretation across the 18 cell/goal combinations: '+ '; '.join(str(n)+' '+esc(k.replace('_',' ')) for k,n in sorted(switchcounts.items()))+'.')
for scope,l in logs.items():
 counts=collections.Counter(r['status'] for r in l);tex.append(esc(scope).capitalize()+' module statuses: '+', '.join(str(n)+' '+k for k,n in sorted(counts.items()))+'.')
tex += [r'\begin{table}[htbp]\centering\small\begin{tabular}{llrrrl}\toprule Configuration & Target & No release & Release & Gain & Incremental utility\\\midrule']
for r in null_utility:
 if r['config']=='original':continue
 tex.append(' & '.join([esc(r['config']),r['task'],fmt(r['no_release_error']),fmt(r['release_error']),fmt(r['improvement']),r['incremental_utility'].replace('_',' ')])+r'\\')
tex += [r'\bottomrule\end{tabular}\caption{A no-event-output baseline reports zero progression. A large tolerance can be met without useful release information. The retained CSV gives paired Monte-Carlo intervals for improvement; this reporting control does not alter primary thresholds or development selection.}\end{table}']
tex.append(r'All configurations and failed/nonregular analyses remain in the retained tables. A failure of the original analysis calibration precludes attributing that problem solely to protection. No switch is asserted merely because a simpler method fails or has an inconclusive bound.')
tex += [r'\begin{table}[htbp]\centering\small\begin{tabular}{llrrrrr}\toprule Cell & Selected config. & TPR & FPR & Effect & Coverage & Slope var.\\\midrule']
for i,cell in enumerate(cells,1):
 for family in ['vector','temporal']:
  c=next(r for r in choices if r['cell']==cell and r['task']=='mean_effect' and r['family']==family)
  config=c['config']
  if config=='NA':continue
  v=next(r for r in summary if r['cell']==cell and r['config']==config and r['phase']=='validation')
  candidates=[r for r in attacks if r['cell']==cell and r['config']==config and r['phase']=='validation']
  strongest=max(candidates,key=lambda r:num(r['tpr']))
  # Pair FPR to the exact setting attaining the displayed mean TPR.
  relevant=[r for r in raw_risks if r['cell']==cell and r['config']==config and r['phase']=='validation' and all(r[k]==strongest[k] for k in ['q','spread','quantum','attack'])]
  paired_fpr=sum(num(r['fpr']) for r in relevant)/len(relevant)
  tex.append(' & '.join(['C'+str(i),esc(config),fmt(strongest['tpr']),fmt(paired_fpr),fmt(v['estimate']),fmt(v['coverage']),fmt(v['variance'])])+r'\\')
tex += [r'\bottomrule\end{tabular}\caption{Numeric mean-effect development choices, where available. TPR is the maximum individual-setting mean over the restricted two/eight-observation suite; FPR belongs to that setting. Coverage counts nonregular/failed analyses as unsuccessful. Estimated effects and variances are diagnostic means over available fits. No equal-risk dominance is inferred.}\end{table}']

(paper/'generated-results.tex').write_text('\n'.join(tex)+'\n')
print('Decision report, figures and generated paper results written.')
