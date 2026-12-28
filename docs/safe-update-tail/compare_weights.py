from summarize import *


def decompose(a, k):
    speed = lambda row, p: num(row, p + k + "16") / num(row, p + k + "32")
    old = total(a, "old_" + k + "16") / total(a, "old_" + k + "32")
    final = total(a, k + "16") / total(a, k + "32")
    fixed = sum(num(row, "old_" + k + "32") * speed(row, "") for row in a) / total(a, "old_" + k + "32")
    improved = sum(speed(row, "") > speed(row, "old_") for row in a)
    return old, fixed, final, improved


if __name__ == "__main__":
    for rows in (read("distinct100"), read("complete8v")):
        for k in ["ms", "search"]:
            print(k, decompose(rows, k))
