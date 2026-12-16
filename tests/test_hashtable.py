"""The immutable lookup must preserve shared table state even on collisions."""

import os
from pathlib import Path
import shlex
import subprocess


def test_const_lookup_preserves_legacy_hash_state(tmp_path):
    source = tmp_path / "test_hashtable.c"
    source.write_text(
        r'''
#include <assert.h>

#include "hashtable.h"

int main (void)
{
  srand (42);
  int expected_random = rand ();
  srand (42);
  hashtable table = new_hashtable (3);
  assert (rand () == expected_random);

  /* Route all keys to the same initial slot and use a step of one. */
  table->a1 = table->b1 = table->a2 = table->b2 = 0;
  insert_hashtable (table, "First", 2);
  insert_hashtable (table, "Second", 9);
  insert_hashtable (table, "Second", 11);
  assert (lookup_hashtable (table, "Second") == 9);
  assert (table->probelength == 2);
  uint32_t last_hash = table->h;

  const struct hashtable_struct *shared = table;
  assert (lookup_hashtable_const (shared, "First") == 2);
  assert (lookup_hashtable_const (shared, "Second") == 9);
  assert (lookup_hashtable_const (shared, "Unknown") == -2);
  assert (table->h == last_hash);
  assert (table->probelength == 2);
  assert (lookup_hashtable (table, "First") == 2);
  assert (table->h != last_hash);
  assert (table->probelength == 1);
  assert (lookup_hashtable (table, "Unknown") == -2);
  del_hashtable (table);
  return 0;
}
''',
        encoding="utf-8",
    )
    lib = Path(__file__).resolve().parents[1] / "lib"
    executable = tmp_path / "test_hashtable"
    subprocess.run(
        [
            *shlex.split(os.environ.get("CC", "cc")),
            "-std=c17",
            "-D_GNU_SOURCE=1",
            "-I",
            str(lib),
            str(source),
            str(lib / "hashtable.c"),
            str(lib / "lowlevel.c"),
            "-lm",
            "-o",
            str(executable),
        ],
        check=True,
        timeout=60,
    )
    subprocess.run([str(executable)], check=True, timeout=10)
