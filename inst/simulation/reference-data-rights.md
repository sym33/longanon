# Referenzdaten: Nutzung und Weitergabe

Geprüft am 20.11.2026. Quellenbezogene Arbeitsentscheidung für den Paketinhalt,
keine pauschale Freigabe beliebiger klinischer Datensätze. Die Paketsoftware
steht derzeit unter GPL-3; Drittanbieter-Daten behalten ihre eigenen Bedingungen.
In dieser Änderung wurden keine Realdaten in das Paket aufgenommen und keine
neuen Nutzungsrechte behauptet.

## PhysioNet Challenge 2012, Version 1.0.0

Primärquelle:
https://physionet.org/content/challenge-2012/1.0.0/

Die Seite bezeichnet die Dateien ausdrücklich als Open Access und nennt die
Open Data Commons Attribution License v1.0. Der datensatzspezifische Lizenztext
ist erreichbar:
https://physionet.org/content/challenge-2012/view-license/1.0.0/

Abschnitt 3 erlaubt Nutzung, Bearbeitung und Weitergabe der Datenbank;
Abschnitt 4 verlangt bei öffentlicher Weitergabe Lizenzhinweis/-URI, Erhaltung
einschlägiger Rechtehinweise und Weitergabe unter diesen Datenbankbedingungen.
Veröffentlichte abgeleitete Werke benötigen ebenfalls die vorgesehene
Quellen-/Lizenzzuordnung. Die Daten dürfen nicht stillschweigend als allein
GPL-lizenzierter eigener Paketinhalt ausgegeben werden. Die Lizenz selbst
grenzt Rechte an der Datenbank von sonstigen Rechten an einzelnen Inhalten ab.

Arbeitsentscheidung: Forschungsbeispiel möglich; eine datensatzrechtliche
Weitergabeoption ist dokumentiert. Für das allgemeine Paket eigene kleine
simulierte Daten bevorzugen und die Originale extern über Quelle und vorhandenen
Reader verwenden. Falls ein Auszug eingebaut wird, Quelle, Version, Auswahl,
Veränderungen und ODC-BY-Hinweise direkt am Datensatz dokumentieren.

## Sepsis Cases – Event Log, Mannhardt (2016)

Primärnachweis:
https://research.tue.nl/en/datasets/sepsis-cases-event-log/

DOI: https://doi.org/10.4121/uuid:915d2bfb-7e84-49ad-a286-dc35f063a460

Die Universitätsseite bestätigt Urheber, Datum und Repository. Die eigentliche
Repository-Landingpage lieferte bei dieser Prüfung HTTP 403; ihre konkreten
Weitergabebedingungen konnten nicht aus dem Primärnachweis verifiziert werden.
Eine Drittanbieter-Kopie nennt allgemeine 4TU-Nutzungsbedingungen und gerade
keine CC-BY-Freigabe. Das ist kein hinreichender Primärbeleg für eine eigene
Lizenzfreigabe; Lizenzen von Sekundärartikeln gelten nicht automatisch für Daten.

Arbeitsentscheidung: keine bestätigte Freigabe zum Mitliefern in longanon.
Vorhandene lokale Forschungsergebnisse und Reader bleiben erhalten. Für neue
Paketbeispiele eigene Simulation nutzen. Für eine spätere Weitergabe erst den
datensatzspezifischen Original-Lizenztext sichern und seine Bedingungen prüfen.
Öffentliche Verfügbarkeit und bereits existierende Kopien begründen allein
keine Neuverteilungsberechtigung.

## Eigene simulierte Paketdaten

Für Beispiele vollständig spezifizierte eigene Gesetze mit neu erzeugten
Einheiten, Markierungen und Messzeiten verwenden. Kein Resampling vollständiger
Personen, kein Kopieren einzelner Verläufe oder exakter Original-Messpläne.
Die bisherige Funktion calibrate_clinical_design() speichert solche Quellpläne
ausdrücklich privat und ist nicht automatisch die passende Grundlage für frei
weitergegebene Beispiele.

Erzeugungsskript, Seed, Modellversion, Datenwörterbuch und Herkunft direkt
beilegen; Datenlizenz explizit dokumentieren. Eine Simulation ist kein pauschaler
Lizenz- oder Datenschutz-Freibrief für von geschützten Originaldaten abgeleitete
Artefakte. Bei vollständig eigenen Gesetzen entfällt hingegen die Notwendigkeit,
diese beiden Referenzdatensätze für lauffähige Beispiele mitzuliefern.
