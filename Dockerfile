FROM python:3.11-slim

WORKDIR /app

# rdkit's manylinux wheel needs these at runtime
RUN apt-get update && apt-get install -y --no-install-recommends \
    libxrender1 libxext6 \
    && rm -rf /var/lib/apt/lists/*

COPY requirements_inference.txt .
RUN pip install --no-cache-dir -r requirements_inference.txt

COPY models/scaffold_random_forest.joblib models/scaffold_random_forest.joblib
COPY thresholds_locked.json .
COPY schemas/ schemas/
COPY scripts/predict_cli.py scripts/predict_cli.py

ENTRYPOINT ["python3", "scripts/predict_cli.py"]
