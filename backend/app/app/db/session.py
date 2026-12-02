from functools import lru_cache

from sqlalchemy import create_engine, text
from sqlalchemy.orm import sessionmaker
from sqlalchemy.ext.automap import automap_base

from app.core.config import settings


class Models:
    pass


Base = automap_base()
engine = create_engine(str(settings.SQLALCHEMY_DATABASE_URI), pool_pre_ping=True)
SessionLocal = sessionmaker(autocommit=False, autoflush=False, bind=engine)
Base.prepare(engine, reflect=True)

models = Models()
for k in Base.classes.keys():
    setattr(models, k, Base.classes[k])


@lru_cache(maxsize=None)
def _integer_bits(table, column):
    """Size in bits of an integer column, or None if the column is not an integer.

    Read from information_schema and not from the reflected models, because a
    library can provide a table such as `conformer` as a view, and views are not
    reflected.
    """
    with engine.connect() as connection:
        row = connection.execute(
            text(
                "SELECT data_type FROM information_schema.columns "
                "WHERE table_schema = 'public' AND table_name = :table AND column_name = :column"
            ),
            {"table": table, "column": column},
        ).fetchone()
    return {"smallint": 16, "integer": 32, "bigint": 64}.get(row[0]) if row else None


def id_for_column(table, column, value):
    """Return `value` in the Python type of an ID column, or None if it cannot be one.

    An ID from the URL arrives as an int when it looks like a number and as a str
    otherwise, while the column is integer in some libraries and text in others.
    Comparing the wrong type is a database error, so convert first. A value that
    no row of the column can hold, such as "abc" for an integer column, gives None.
    """
    bits = _integer_bits(table, column)
    if bits is None:
        return str(value)
    try:
        number = int(value)
    except (TypeError, ValueError):
        return None
    return number if -2**(bits - 1) <= number < 2**(bits - 1) else None
