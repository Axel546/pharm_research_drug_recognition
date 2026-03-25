FROM continuumio/miniconda3:24.7.1-0

WORKDIR /app

RUN conda install -y -c conda-forge rdkit python=3.10 && \
    conda clean -afy

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY . .

RUN python manage.py collectstatic --noinput

EXPOSE 8000

CMD ["gunicorn", "webapp.nps_web.wsgi:application", \
     "--bind", "0.0.0.0:8000", \
     "--workers", "2", \
     "--timeout", "120"]
