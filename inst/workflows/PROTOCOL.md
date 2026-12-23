# Fester Vergleichsplan für den konsolidierten Paketkern

Dieser Plan wurde vor dem 64-Kohorten-Lauf festgelegt. Ein vorheriger
Zwei-Kohorten-Durchlauf diente ausschließlich der Prüfung der Ausführbarkeit.
Es werden keine Parameter anhand der Vergleichsergebnisse optimiert.
Änderungen und neue Läufe benötigen eigene Ergebnisverzeichnisse.

## Gemeinsam

- Ausschließlich synthetische Eingaben, keine klinischen Daten.
- 64 unabhängige Kohorten je Szenario; 96 Personen in numerischen Kohorten,
  48 im Ereignislog. Zufallsströme trennen Kohorten, Szenarien und Methoden.
- Reguläre und unregelmäßige Daten haben glatte, scharf lokalisierte oder
  von Personeneffekten abhängige Beobachtungsszenarien. Das letzte Szenario
  betrifft informative Messzeiten; es ist kein allgemeines Missingnessmodell.
- Numerische Zielgröße: latenter Mittelverlauf der jeweils erzeugten Kohorte.
  Zusätzlich wird gegen eine neue, unabhängig erzeugte Testkohorte geprüft.
- DP: je Mechanismus epsilon=0.8, delta=1e-6, feste öffentliche Kohortengröße,
  ersetzte vollständige Patientenhistorie. Jede reale gemeinsame Veröffentlichung
  müsste die Budgets addieren; diese Simulation ist keine gemeinsame DP-Freigabe.
- Alle Personen sind an beiden öffentlichen Endpunkten beobachtet.
  Keine Extrapolation, keine Schlussfolgerung für unbeobachtete Endstücke.
- Fehler und Warnungen werden je Aufruf gespeichert. Zusammenfassungen sind
  bedingt auf verfügbare Werte; Zahl versuchter und erfolgreicher Paare bleibt sichtbar.
- Punktweise 95%-Monte-Carlo-t-Intervalle beziehen sich auf unabhängige Kohorten.
  Sie sind keine Patientenintervalle und keine simultanen Entscheidungsgrenzen.
  Es wird kein universeller Sieger und keine neue Methodenzulassung abgeleitet.

## Unregelmäßige Verläufe: Hauptanwendung

Je Person sieben Messungen, davon fünf zufällige innere Zeitpunkte. Rauschen
mit SD 0.08, Personeninterzept und -steigung jeweils SD 0.2. Zielgitter: 17
Punkte in [0,1]. P-Splines: sechs kubische Basisfunktionen, lambda=0.01.

Hauptvergleich: funktionaler Gauß-Mittelwert gegen lineare Interpolation plus
Gauß-Mittelwert mit sechs festen Kosinuskomponenten. Der zusätzliche Vergleich
mit allen 17 Komponenten zeigt den Einfluss höherer Freigabedimension.
Ungeschützte Interpolations- und Spline-Mittel zeigen den Modellierungsfehler.

Die funktionale Normgrenze ist 1.8. Diskrete Kosinuskoeffizienten werden mit
1.8*sqrt(17) geclippt. Das entspricht einer RMS-Skalierung auf dem Gitter,
ist aber keine identische integrierte L2-Metrik. Gleiche Schutzparameter
ersetzen diese Unterschiedlichkeit der Zielgrößen nicht.

Metriken: mittlerer quadratischer Kurvenfehler, Endpunkt-, Steigungs- und
Flächenfehler; Fehler gegen den Mittelwert unabhängiger Testpersonen.
Modellfehler, Verschiebung durch Clipping und Clippinganteil separat ausweisen.
Die Fehlerkomponenten sind nicht additiv, da Kreuzterme auftreten können.
Private evaluate_release()-Audits zeigen zusätzlich, welche Rohdatenmerkmale
für ein Aggregat ausdrücklich nicht vergleichbar sind.

## Reguläre Verläufe

Fünf Kosinuskomponenten gegen alle 17 Komponenten, gleiche öffentliche
Normgrenze und gleiche DP-Parameter. Ungeschütztes Kohortenmittel als
Nutzenreferenz. Dieselben latenten Kurvenszenarien und dieselben Zielmetriken.
Die dimensionale Rauschreduktion wird gegen Modellierungsverlust geprüft.
Ein Aggregate-Mittelwert erzeugt keine individuellen Patientenverläufe.

## Ereignisfolgen

Szenarien: gemischte Therapiepfade, vollständig attributgebundene Therapie und
sechs seltene individuelle Pfade. Zeitbreite 1, k=4, L=2, beta=0.5;
öffentliche Referenzprävalenz (0.5,0.5). Jeder Patient hat ein Eingangsereignis.

Vergleich mit einer konservativen vollständigen Pfadunterdrückung:
Nur ausreichend große und attributverträgliche vollständige Pfadstrata bleiben.
Der gesamte ursprüngliche Roster bleibt erhalten. Danach prüft derselbe
vollständige Teilfolgenverifizierer das Ergebnis. Bei einem verbleibenden
Attributproblem werden alle Ereignisse unterdrückt und erneut geprüft.
Das ist eine einfache Referenz mit demselben Schutzmodell, kein optimiertes
externes Verfahren. Bin-only bleibt ein ausdrücklich ungeschützter Vergleich.

Metriken: Ereignisretention, Anteil leerer Historien, Veränderung der
Therapie-X-Ereignislast pro Kohortenmitglied und des entry→X-Übergangsanteils.
Jede geschützte Ausgabe muss den vollständigen positiven Teilfolgen- und
Attributtest bestehen. Ereignisabwesenheit, Pfadlänge, externes Wissen und
Datensatzmitgliedschaft sind nicht Teil dieses Schutzvertrags.

## Synthese und Augmentation

Funktionale Gauß-Synthese gegen Resampling der modellierten Trainingskurven,
jeweils 96 Ziehungen. Mittelwert- und Kovarianzfehler gegen unabhängig erzeugte
Testpersonen messen. Beide Verfahren sind ungeschützt. Die Szenarien prüfen
keine beliebige Multimodalität oder seltene klinische Pfade.

Phasenaugmentation ergänzt das reguläre Training um eine Kopie. Eine feste
AR(1)-Regression wird gegen dieselbe Regression ohne Augmentation geprüft.
Alle Messpunkte eines Testpatienten bleiben außerhalb des Trainings.
Auswertungsmetrik ist der mittlere Ein-Schritt-Vorhersagefehler.
Keine Behauptung zu anderen Lernverfahren, Labels oder Anonymität.

## Reproduktion

Aus dem Quellprojekt:

```sh
Rscript inst/examples/core-case-studies.R validation/core-workflows/results 64
```

Aus einem installierten Paket mit den neuen Workflows:

```r
library(longanon)
source(system.file("workflows", "core.R", package="longanon"))
run_core_cases("new-local-results", repetitions=64)
```

Ein bereits gefülltes Zielverzeichnis wird abgelehnt. Berichte, Tabellen,
Sitzungsinformationen und Kurvenabbildungen werden lokal erzeugt. Für echte
private Daten wäre dies keine veröffentlichbare oder geschützte Auswertung.
