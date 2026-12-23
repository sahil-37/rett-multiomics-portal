FROM python:3.12-slim
RUN pip install --no-cache-dir uv==0.9.* && useradd --create-home app
WORKDIR /srv
COPY pyproject.toml uv.lock ./
RUN uv sync --frozen --no-dev --no-install-project
COPY rettportal rettportal
COPY sql sql
ENV PATH="/srv/.venv/bin:$PATH" PYTHONUNBUFFERED=1
USER app
EXPOSE 8050
CMD ["gunicorn", "--bind", "0.0.0.0:8050", "--workers", "2", "--timeout", "60", "rettportal.app.main:server"]
