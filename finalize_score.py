"""Local adapter; hosted runs use the pinned verify workflow."""
import subprocess,sys
subprocess.run([sys.executable,"-m","llm_verifier","finalize","--intake",".yukon/work/intake.json","--initial",".yukon/work/initial.json","--initial-review",".yukon/work/review.json","--score",".yukon/score.json","--dossier",".yukon/dossier.json"],check=True)
