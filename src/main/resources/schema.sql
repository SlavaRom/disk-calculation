CREATE TABLE IF NOT EXISTS calculations (
    id UUID PRIMARY KEY,
    title VARCHAR(200),
    comment TEXT,
    created_at TIMESTAMPTZ NOT NULL DEFAULT now(),
    result JSONB NOT NULL
);
