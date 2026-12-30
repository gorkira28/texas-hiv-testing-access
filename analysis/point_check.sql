-- Independent aggregate checks on the Python-recoded survey records.
SELECT age, provider, COUNT(*) AS sql_n, SUM(tested)::BIGINT AS sql_yes,
       100 * SUM(weight * tested) / SUM(weight) AS sql_pct
FROM records
WHERE age IS NOT NULL AND provider IS NOT NULL AND tested IS NOT NULL
GROUP BY age, provider
