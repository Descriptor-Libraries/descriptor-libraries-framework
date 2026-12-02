from sqlalchemy import BigInteger, create_engine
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


def id_for_column(table, column, value):
    """Return `value` in the Python type of an ID column, or None if it cannot be one.

    An ID from the URL arrives as an int when it looks like a number and as a str
    otherwise, while the column is integer in some libraries and text in others.
    Comparing the wrong type is a database error, so convert first. A value that
    no row of the column can hold, such as "abc" for an integer column, gives None.
    """
    column_type = Base.metadata.tables[table].c[column].type
    if column_type.python_type is not int:
        return str(value)
    try:
        number = int(value)
    except (TypeError, ValueError):
        return None
    bits = 63 if isinstance(column_type, BigInteger) else 31
    return number if -2**bits <= number < 2**bits else None
