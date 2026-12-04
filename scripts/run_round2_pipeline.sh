#!/bin/bash
# Laesst Runde 2 (TLS-Suche -> Vetting -> Bericht-Ergaenzung) automatisch
# durchlaufen und committed nach jeder Phase. Bei einem Abbruch (z.B.
# Container-Neustart) kann dasselbe Skript erneut gestartet werden: die
# TLS-Suche ist checkpointed/resumable, Vetting und Bericht-Ergaenzung
# laufen nur, wenn die TLS-Suche vollstaendig ist bzw. noch nicht
# gemacht wurden.
set -e
cd /home/user/exoplanetsuche

N_SELECTED=$(($(wc -l < results/phase2/selected_stars_round2.csv) - 1))

echo "=== Phase: TLS-Suche Runde 2 ==="
ATTEMPT=0
while true; do
    N_DONE=$(($(wc -l < results/phase2/tls_results_round2.csv 2>/dev/null || echo 1) - 1))
    if [ "$N_DONE" -ge "$N_SELECTED" ]; then
        echo "TLS-Suche Runde 2 vollstaendig ($N_DONE/$N_SELECTED)."
        break
    fi
    ATTEMPT=$((ATTEMPT + 1))
    if [ "$ATTEMPT" -gt 100 ]; then
        echo "Abbruch: mehr als 100 Neustart-Versuche, etwas haengt dauerhaft."
        exit 1
    fi
    echo "Starte/setze TLS-Suche fort ($N_DONE/$N_SELECTED bisher, Versuch $ATTEMPT) ..."
    python3 -u scripts/phase2_tls_search_round2.py || true
    N_DONE_AFTER=$(($(wc -l < results/phase2/tls_results_round2.csv 2>/dev/null || echo 1) - 1))
    # Checkpoint committen, damit Fortschritt bei einem Abbruch nicht verloren geht
    if [ "$N_DONE_AFTER" -gt "$N_DONE" ]; then
        git add results/phase2/tls_results_round2.csv results/phase2/plots_round2/ 2>/dev/null || true
        git commit -q -m "Runde 2: TLS-Suche Zwischenstand ($N_DONE_AFTER/$N_SELECTED)

Co-Authored-By: Claude Sonnet 5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01MBarieuN9y5j2WMh5mcCVe" || true
        git push -q || true
    fi
done

git add results/phase2/tls_results_round2.csv results/phase2/plots_round2/ 2>/dev/null || true
git commit -q -m "$(cat <<'EOF'
Runde 2: TLS-Suche fuer alle 50 neuen Sterne abgeschlossen

Co-Authored-By: Claude Sonnet 5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01MBarieuN9y5j2WMh5mcCVe
EOF
)" || echo "(nichts zu committen)"
git push -q || echo "(push fehlgeschlagen, wird spaeter erneut versucht)"

if [ ! -f results/phase2/vetting_results_round2.csv ]; then
    echo "=== Phase: Vetting Runde 2 ==="
    python3 -u scripts/phase2_vetting_round2.py
    git add results/phase2/vetting_results_round2.csv
    git commit -q -m "$(cat <<'EOF'
Runde 2: Vetting der neuen Kandidaten abgeschlossen

Co-Authored-By: Claude Sonnet 5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01MBarieuN9y5j2WMh5mcCVe
EOF
)"
    git push -q
else
    echo "Vetting Runde 2 bereits vorhanden, uebersprungen."
fi

if ! grep -q "Runde 2: Eine zweite" results/bericht.md; then
    echo "=== Phase: Bericht um Runde 2 ergaenzen ==="
    python3 -u scripts/phase2_append_round2_report.py
    git add results/bericht.md
    git commit -q -m "$(cat <<'EOF'
bericht.md: Runde 2 (zweite 50-Sterne-Stichprobe) ergaenzt

Co-Authored-By: Claude Sonnet 5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01MBarieuN9y5j2WMh5mcCVe
EOF
)"
    git push -q
else
    echo "Bericht-Abschnitt zu Runde 2 bereits vorhanden, uebersprungen."
fi

echo "=== Runde-2-Pipeline fertig. ==="
