FROM python:3.12-alpine

WORKDIR /srv
COPY . .

ENV PORT=8080
EXPOSE 8080

CMD ["python3", "server.py"]
